#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Automated astronomical data processing pipeline backend.
Scans data directory, organizes calibration files by filter, and populates SQLite database.
"""

import os
import sys
import sqlite3
import glob
from pathlib import Path
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation, AltAz
from astropy.wcs import WCS
import astropy.units as u
import numpy as np
import subprocess
import re
from datetime import datetime
import requests
from urllib.parse import urlencode

# Optional imports for photometry (only needed for aperture_photometry operations)
try:
    from photutils.detection import DAOStarFinder
    from photutils.background import MMMBackground, MADStdBackgroundRMS
    from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
    from photutils.centroids import centroid_quadratic
    PHOTUTILS_AVAILABLE = True
except ImportError:
    PHOTUTILS_AVAILABLE = False
    print("Warning: photutils not installed. Aperture photometry will not be available.")

try:
    from scipy.optimize import curve_fit
    SCIPY_AVAILABLE = True
except ImportError:
    SCIPY_AVAILABLE = False


class WombatPipeline:
    def __init__(self, data_dir='./data', db_path='wombatpipeline.db', astap_path='C:/Program Files/astap/astap_cli.exe', dry_run=False, cleanup=False, max_workers=None):
        """
        Initialize the pipeline.
        
        Args:
            data_dir: Root directory containing night subdirectories
            db_path: Path to SQLite database
            astap_path: Path to ASTAP CLI executable (default: C:/Program Files/astap/astap_cli.exe)
            dry_run: If True, show what would be done without modifying files or database
            max_workers: Maximum number of parallel workers (default: CPU count)
        """
        self.data_dir = Path(data_dir)
        self.db_path = db_path
        self.astap_path = astap_path
        self.cleanup = cleanup
        self.conn = None
        self.dry_run = dry_run
        self.max_workers = max_workers if max_workers else os.cpu_count()
        self.fov_height = None  # Field of view height in arcminutes (image scale)
        self.cloud_sigma = 3.0  # Sigma threshold for cloud-frame rejection
        
        if self.dry_run:
            print("="*60)
            print("DRY RUN MODE - No files or database will be modified")
            print("="*60)
        
    def setup_database(self):
        """Create database and tables if they don't exist."""
        if self.dry_run:
            print("[DRY RUN] Would connect to database and create tables if needed")
            # Use in-memory database for dry run
            self.conn = sqlite3.connect(':memory:')
        else:
            self.conn = sqlite3.connect(self.db_path)
        cursor = self.conn.cursor()
        
        # Create target table
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS target (
                date TEXT NOT NULL,
                target_name TEXT NOT NULL,
                filter TEXT,
                num_images INTEGER DEFAULT 0,
                proc_bias INTEGER DEFAULT 0,
                proc_flat INTEGER DEFAULT 0,
                apphot INTEGER DEFAULT 0,
                submitted INTEGER DEFAULT 0,
                chart_id TEXT,
                variable_auid TEXT,
                check_star_label TEXT,
                PRIMARY KEY (date, target_name, filter)
            )
        ''')
        
        # Add check_star_label column if it doesn't exist (migration)
        try:
            cursor.execute('ALTER TABLE target ADD COLUMN check_star_label TEXT')
            self.conn.commit()
        except Exception:
            pass  # Column already exists
        
        # Create calibration table
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS cal (
                date TEXT NOT NULL,
                cal_type TEXT NOT NULL,
                filter TEXT,
                num_images INTEGER,
                PRIMARY KEY (date, cal_type, filter)
            )
        ''')
        
        # Create WCS table for plate solving results
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS wcs (
                date TEXT NOT NULL,
                target_name TEXT NOT NULL,
                filter TEXT,
                filename TEXT NOT NULL,
                success INTEGER DEFAULT 0,
                ra_deg REAL,
                dec_deg REAL,
                solve_time REAL,
                num_stars INTEGER,
                faintest_mag REAL,
                fov_deg REAL,
                error_message TEXT,
                timestamp TEXT,
                quality_flag TEXT DEFAULT NULL,
                PRIMARY KEY (date, target_name, filter, filename)
            )
        ''')

        # Migration: add quality_flag column to existing databases that don't have it
        try:
            cursor.execute('ALTER TABLE wcs ADD COLUMN quality_flag TEXT DEFAULT NULL')
        except Exception:
            pass  # Column already exists
        
        self.conn.commit()
        print(f"Database setup complete: {self.db_path}")
        
    def get_filter_from_fits(self, fits_path):
        """
        Extract filter information from FITS header.
        
        Args:
            fits_path: Path to FITS file
            
        Returns:
            Filter name or None if not found
        """
        try:
            with fits.open(fits_path) as hdul:
                header = hdul[0].header
                # Try common filter header keywords
                for key in ['FILTER', 'FILTER1', 'FILTNAM', 'FILT']:
                    if key in header:
                        return header[key].strip()
        except Exception as e:
            print(f"Warning: Could not read filter from {fits_path}: {e}")
        return None
        
    def organize_flats_by_filter(self, flat_dir):
        """
        Organize flat frames into subdirectories by filter.
        
        Args:
            flat_dir: Path to Flat directory
            
        Returns:
            Dictionary mapping filters to list of FITS files
        """
        filter_files = {}
        fits_files = list(flat_dir.glob('*.fits'))
        
        for fits_file in fits_files:
            filter_name = self.get_filter_from_fits(fits_file)
            if filter_name:
                if filter_name not in filter_files:
                    filter_files[filter_name] = []
                filter_files[filter_name].append(fits_file)
        
        # Create subdirectories and move files
        for filter_name, files in filter_files.items():
            filter_subdir = flat_dir / f"Flat{filter_name}"
            if self.dry_run:
                print(f"[DRY RUN] Would create directory: {filter_subdir}")
            else:
                filter_subdir.mkdir(exist_ok=True)
            
            for fits_file in files:
                dest = filter_subdir / fits_file.name
                if not dest.exists():
                    if self.dry_run:
                        print(f"[DRY RUN] Would move {fits_file.name} to {filter_subdir.name}/")
                    else:
                        fits_file.rename(dest)
                    
        return filter_files
        
    def count_images(self, directory):
        """Count FITS images in a directory."""
        if not directory.exists():
            return 0
        return len(list(directory.glob('*.fits')))
    
    def extract_filter_from_dirname(self, dirname):
        """
        Extract filter name from flat directory name.
        Handles: FlatV, Flat_V, FlatWizard
        
        Args:
            dirname: Directory name (e.g., 'FlatV', 'Flat_V')
            
        Returns:
            Filter name (e.g., 'V') or the full name if can't parse
        """
        # Remove 'Flat' prefix (case insensitive)
        import re
        # Match 'Flat' followed by optional underscore, then capture the rest
        match = re.match(r'[Ff]lat_?(.+)', dirname)
        if match:
            return match.group(1)
        return dirname
        
    def create_master_bias(self, bias_dir):
        """
        Create master bias from individual bias frames using median combination with sigma clipping.
        
        Args:
            bias_dir: Path to Bias directory
            
        Returns:
            True if master bias was created, False otherwise
        """
        mbias_path = bias_dir / 'mbias.fits'
        
        # Skip if master bias already exists
        if mbias_path.exists():
            print(f"    Master bias already exists - skipping")
            return False
            
        # Get all bias frames
        bias_files = sorted(bias_dir.glob('*.fits'))
        if len(bias_files) < 3:
            print(f"    Not enough bias frames ({len(bias_files)} < 3) - skipping master bias creation")
            return False
        
        # Skip processing in dry-run mode
        if self.dry_run:
            print(f"    [DRY RUN] Would create master bias from {len(bias_files)} frames")
            return True
            
        print(f"    Creating master bias from {len(bias_files)} frames...")
        
        # Load all bias frames into a 3D array
        bias_data = []
        for bias_file in bias_files:
            with fits.open(bias_file) as hdul:
                bias_data.append(hdul[0].data.astype(np.float32))
        
        bias_cube = np.array(bias_data)
        
        # Median combine with sigma clipping
        # Clip outliers at 3 sigma, then take median
        median_bias = np.median(bias_cube, axis=0)
        std_bias = np.std(bias_cube, axis=0)
        
        # Mask outliers
        mask = np.abs(bias_cube - median_bias) > 3 * std_bias
        masked_cube = np.ma.array(bias_cube, mask=mask)
        
        # Final median
        master_bias = np.ma.median(masked_cube, axis=0).filled(median_bias)
        
        # Save master bias
        with fits.open(bias_files[0]) as hdul:
            hdu = fits.PrimaryHDU(master_bias.astype(np.float32), header=hdul[0].header)
            hdu.header['HISTORY'] = f'Master bias created from {len(bias_files)} frames'
            hdu.header['HISTORY'] = 'Median combined with 3-sigma clipping'
            hdu.writeto(mbias_path, overwrite=True)
        
        print(f"    Created master bias: {mbias_path.name}")
        return True
        
    def create_master_flat(self, flat_dir, filter_name):
        """
        Create master flat from individual flat frames using normalized median combination with sigma clipping.
        
        Args:
            flat_dir: Path to FlatX directory (e.g., FlatV, FlatB)
            filter_name: Filter name (e.g., 'V', 'B')
            
        Returns:
            True if master flat was created, False otherwise
        """
        mflat_path = flat_dir / f'mflat{filter_name}.fits'
        
        # Check for existing master flat with various naming conventions
        # Common patterns: mflatV.fits, mFlatV.fits, mVflat.fits, masterFlatV.fits
        possible_names = [
            f'mflat{filter_name}.fits',
            f'mFlat{filter_name}.fits',
            f'm{filter_name}flat.fits',
            f'master{filter_name}flat.fits',
            f'masterFlat{filter_name}.fits',
            f'MasterFlat{filter_name}.fits',
        ]
        
        for name in possible_names:
            existing = flat_dir / name
            if existing.exists():
                print(f"    Master flat already exists ({name}) - skipping")
                return False
        
        # Skip if our standard master flat already exists
        if mflat_path.exists():
            print(f"    Master flat already exists - skipping")
            return False
            
        # Get all flat frames
        flat_files = sorted(flat_dir.glob('*.fits'))
        # Exclude any existing master flat
        flat_files = [f for f in flat_files if not f.name.startswith('mflat')]
        
        if len(flat_files) < 3:
            print(f"    Not enough flat frames ({len(flat_files)} < 3) - skipping master flat creation")
            return False
        
        # Skip processing in dry-run mode
        if self.dry_run:
            print(f"    [DRY RUN] Would create master flat{filter_name} from {len(flat_files)} frames")
            return True
            
        print(f"    Creating master flat{filter_name} from {len(flat_files)} frames...")
        
        # Load and normalize all flat frames
        normalized_flats = []
        for flat_file in flat_files:
            with fits.open(flat_file) as hdul:
                flat_data = hdul[0].data.astype(np.float32)
                # Normalize by median
                median_val = np.median(flat_data)
                if median_val > 0:
                    normalized_flats.append(flat_data / median_val)
                else:
                    print(f"    Warning: {flat_file.name} has median <= 0, skipping")
        
        if len(normalized_flats) < 3:
            print(f"    Not enough valid flat frames after normalization - skipping")
            return False
            
        flat_cube = np.array(normalized_flats)
        
        # Median combine with sigma clipping
        median_flat = np.median(flat_cube, axis=0)
        std_flat = np.std(flat_cube, axis=0)
        
        # Mask outliers at 3 sigma
        mask = np.abs(flat_cube - median_flat) > 3 * std_flat
        masked_cube = np.ma.array(flat_cube, mask=mask)
        
        # Final median
        master_flat = np.ma.median(masked_cube, axis=0).filled(median_flat)
        
        # Save master flat
        with fits.open(flat_files[0]) as hdul:
            hdu = fits.PrimaryHDU(master_flat.astype(np.float32), header=hdul[0].header)
            hdu.header['HISTORY'] = f'Master flat created from {len(normalized_flats)} frames'
            hdu.header['HISTORY'] = 'Normalized and median combined with 3-sigma clipping'
            hdu.writeto(mflat_path, overwrite=True)
        
        print(f"    Created master flat: {mflat_path.name}")
        return True
        
    def _upsert_cal(self, cursor, night_name, cal_type, filter_name, num_images):
        """Insert or update a calibration record only if it doesn't already exist with the same count."""
        cursor.execute('SELECT num_images FROM cal WHERE date=? AND cal_type=? AND (filter=? OR (filter IS NULL AND ? IS NULL))',
                       (night_name, cal_type, filter_name, filter_name))
        existing = cursor.fetchone()
        if existing and existing[0] == num_images:
            print(f"  {cal_type} ({filter_name}) calibration already recorded: {num_images} images (skipping)")
        else:
            cursor.execute('''
                INSERT OR REPLACE INTO cal (date, cal_type, filter, num_images)
                VALUES (?, ?, ?, ?)
            ''', (night_name, cal_type, filter_name, num_images))
            print(f"  {'Updated' if existing else 'Added'} {cal_type} ({filter_name}) calibration: {num_images} images")

    def process_night(self, night_dir):
        """
        Process a single night directory.
        
        Args:
            night_dir: Path to night directory
        """
        night_name = night_dir.name
        print(f"\nProcessing night: {night_name}")
        
        bias_dir = night_dir / 'Bias'
        flat_dir = night_dir / 'Flat'
        light_dir = night_dir / 'Light'
        
        # Support alternative structure: FLAT and LIGHT directories
        # Check for uppercase FLAT and LIGHT as well
        if not flat_dir.exists() and (night_dir / 'FLAT').exists():
            flat_dir = night_dir / 'FLAT'
        if not light_dir.exists() and (night_dir / 'LIGHT').exists():
            light_dir = night_dir / 'LIGHT'
        
        # Check if Light directory exists - if not, ignore this night
        if not light_dir.exists():
            print(f"  No Light directory found - skipping night {night_name}")
            return
            
        cursor = self.conn.cursor()
        
        # Process Bias calibrations
        if bias_dir.exists():
            num_bias = self.count_images(bias_dir)
            if num_bias > 0:
                if self.dry_run:
                    print(f"  [DRY RUN] Would add Bias calibration: {num_bias} images")
                else:
                    cursor.execute('SELECT num_images FROM cal WHERE date=? AND cal_type=? AND filter IS NULL',
                                   (night_name, 'Bias'))
                    existing = cursor.fetchone()
                    if existing and existing[0] == num_bias:
                        print(f"  Bias calibration already recorded: {num_bias} images (skipping)")
                    else:
                        cursor.execute('''
                            INSERT OR REPLACE INTO cal (date, cal_type, filter, num_images)
                            VALUES (?, ?, ?, ?)
                        ''', (night_name, 'Bias', None, num_bias))
                        print(f"  {'Updated' if existing else 'Added'} Bias calibration: {num_bias} images")
                
                # Create master bias if needed
                self.create_master_bias(bias_dir)
        
        # Process Flat calibrations
        if flat_dir.exists():
            # Check for FlatWizard subdirectory (common structure)
            flat_wizard_dir = flat_dir / 'FlatWizard'
            if flat_wizard_dir.exists() and flat_wizard_dir.is_dir():
                # Check for loose FITS files that need organizing
                fits_in_flat = list(flat_wizard_dir.glob('*.fits'))
                if fits_in_flat:
                    print(f"  Found {len(fits_in_flat)} flat frames in FlatWizard subdirectory")
                    print(f"  Organizing flat frames by filter...")
                    # Organize directly from FlatWizard into filter subdirectories
                    filter_files = self.organize_flats_by_filter(flat_wizard_dir)
                    
                    # Report and process each filter
                    for filter_name, files in filter_files.items():
                        num_flats = len(files)
                        if num_flats > 0:
                            if self.dry_run:
                                print(f"  [DRY RUN] Would add Flat{filter_name} calibration: {num_flats} images")
                            else:
                                self._upsert_cal(cursor, night_name, 'Flat', filter_name, num_flats)
                            
                            # Create master flat if needed (use the subdirectory path)
                            filter_subdir = flat_wizard_dir / f"Flat{filter_name}"
                            if not self.dry_run or filter_subdir.exists():
                                self.create_master_flat(filter_subdir, filter_name)
                else:
                    # No loose files - check for already-organized Flat* subdirectories
                    filter_subdirs = list(flat_wizard_dir.glob('Flat*'))
                    if filter_subdirs:
                        for filter_subdir in filter_subdirs:
                            if filter_subdir.is_dir():
                                filter_name = self.extract_filter_from_dirname(filter_subdir.name)
                                num_flats = self.count_images(filter_subdir)
                                if num_flats > 0:
                                    if self.dry_run:
                                        print(f"  [DRY RUN] Would add Flat{filter_name} calibration: {num_flats} images")
                                    else:
                                        self._upsert_cal(cursor, night_name, 'Flat', filter_name, num_flats)
                                    
                                    # Create master flat if needed
                                    self.create_master_flat(filter_subdir, filter_name)
            else:
                # Original behavior: look for flats directly in Flat directory
                fits_in_flat = list(flat_dir.glob('*.fits'))
                if fits_in_flat:
                    print(f"  Organizing {len(fits_in_flat)} flat frames by filter...")
                    filter_files = self.organize_flats_by_filter(flat_dir)
                    
                    # Report and process each filter
                    for filter_name, files in filter_files.items():
                        num_flats = len(files)
                        if num_flats > 0:
                            if self.dry_run:
                                print(f"  [DRY RUN] Would add Flat{filter_name} calibration: {num_flats} images")
                            else:
                                self._upsert_cal(cursor, night_name, 'Flat', filter_name, num_flats)
                            
                            # Create master flat if needed
                            filter_subdir = flat_dir / f"Flat{filter_name}"
                            if not self.dry_run or filter_subdir.exists():
                                self.create_master_flat(filter_subdir, filter_name)
                else:
                    # No loose files - check for already-organized Flat* subdirectories
                    filter_subdirs = list(flat_dir.glob('Flat*'))
                    if filter_subdirs:
                        for filter_subdir in filter_subdirs:
                            if filter_subdir.is_dir() and filter_subdir.name != 'FlatWizard':
                                filter_name = self.extract_filter_from_dirname(filter_subdir.name)
                                num_flats = self.count_images(filter_subdir)
                                if num_flats > 0:
                                    if self.dry_run:
                                        print(f"  [DRY RUN] Would add Flat{filter_name} calibration: {num_flats} images")
                                    else:
                                        self._upsert_cal(cursor, night_name, 'Flat', filter_name, num_flats)
                                    
                                    # Create master flat if needed
                                    self.create_master_flat(filter_subdir, filter_name)
        
        # Process Light targets
        for target_dir in light_dir.iterdir():
            if target_dir.is_dir():
                target_name = target_dir.name
                
                # Get all FITS files and group by filter
                fits_files = list(target_dir.glob('*.fits'))
                
                # Check for AAVSO reports indicating completed work
                # Look in both target directory and Reduced_images/ReducedImages subdirectory (legacy naming)
                aavso_reports = list(target_dir.glob('AAVSO_AID_Report_*.txt'))
                reduced_dir = target_dir / 'Reduced_images'
                reduced_dir_legacy = target_dir / 'ReducedImages'
                if reduced_dir.exists():
                    aavso_reports.extend(list(reduced_dir.glob('AAVSO_AID_Report_*.txt')))
                elif reduced_dir_legacy.exists():
                    aavso_reports.extend(list(reduced_dir_legacy.glob('AAVSO_AID_Report_*.txt')))
                    reduced_dir = reduced_dir_legacy  # Use legacy dir for subsequent checks
                
                photometry_tables = list(target_dir.glob('*_photometry.tbl'))
                if reduced_dir.exists():
                    photometry_tables.extend(list(reduced_dir.glob('*_photometry.tbl')))
                
                # If AAVSO report exists (regardless of FITS files), this is completed/submitted work
                if aavso_reports:
                    # Try to determine filter from FITS files if present
                    if fits_files:
                        # Get filter from first FITS file
                        filter_name = self.get_filter_from_fits(fits_files[0])
                        num_images = len(fits_files)
                    else:
                        # No FITS files - use default
                        filter_name = 'V'
                        num_images = 0
                    
                    if self.dry_run:
                        print(f"  [DRY RUN] Would add completed target: {target_name} (filter: {filter_name}, submitted)")
                    else:
                        try:
                            cursor.execute('''
                                INSERT INTO target (date, target_name, filter, num_images, proc_bias, proc_flat, apphot, submitted)
                                VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                            ''', (night_name, target_name, filter_name, num_images, 'completed', 'completed', 'submitted', 1))
                            print(f"  Added completed target: {target_name} (filter: {filter_name}, work already submitted)")
                        except sqlite3.IntegrityError:
                            # Update existing entry to mark as submitted
                            cursor.execute('''
                                UPDATE target SET submitted = 1, apphot = 'submitted'
                                WHERE date = ? AND target_name = ?
                            ''', (night_name, target_name))
                            print(f"  Updated target: {target_name} - marked as submitted")
                    continue
                
                # No AAVSO report - process as normal target needing work
                filter_counts = {}
                
                for fits_file in fits_files:
                    filter_name = self.get_filter_from_fits(fits_file)
                    if filter_name not in filter_counts:
                        filter_counts[filter_name] = 0
                    filter_counts[filter_name] += 1
                
                # Insert a row for each filter
                for filter_name, num_images in filter_counts.items():
                    if self.dry_run:
                        print(f"  [DRY RUN] Would add target: {target_name} (filter: {filter_name}, images: {num_images})")
                    else:
                        try:
                            cursor.execute('''
                                INSERT INTO target (date, target_name, filter, num_images, proc_bias, proc_flat, apphot, submitted)
                                VALUES (?, ?, ?, ?, 0, 0, 0, 0)
                            ''', (night_name, target_name, filter_name, num_images))
                            print(f"  Added target: {target_name} (filter: {filter_name}, images: {num_images})")
                        except sqlite3.IntegrityError:
                            print(f"  Target {target_name} with filter {filter_name} already exists for {night_name} - skipping")
        
        self.conn.commit()
        
    def find_closest_calibration(self, target_date, cal_type, filter_name=None):
        """
        Find the closest calibration file (forward or backward in time).
        
        Args:
            target_date: Date string of the target night
            cal_type: 'Bias' or 'Flat'
            filter_name: Filter name (required for Flat, None for Bias)
            
        Returns:
            Tuple of (cal_date, cal_path) or (None, None) if not found
        """
        cursor = self.conn.cursor()
        
        if cal_type == 'Bias':
            cursor.execute('''
                SELECT date FROM cal 
                WHERE cal_type = 'Bias' 
                ORDER BY ABS(JULIANDAY(date) - JULIANDAY(?))
                LIMIT 1
            ''', (target_date,))
        else:  # Flat
            cursor.execute('''
                SELECT date FROM cal 
                WHERE cal_type = 'Flat' AND filter = ?
                ORDER BY ABS(JULIANDAY(date) - JULIANDAY(?))
                LIMIT 1
            ''', (filter_name, target_date))
        
        result = cursor.fetchone()
        if not result:
            return None, None
            
        cal_date = result[0]
        
        # Build path to calibration file
        # If data_dir is a single night directory, look in parent for other dates
        if self.data_dir.name == target_date:
            # data_dir IS the night directory, so parent contains all nights
            base_dir = self.data_dir.parent / cal_date
        else:
            # data_dir contains multiple night directories
            base_dir = self.data_dir / cal_date
        
        if cal_type == 'Bias':
            cal_path = base_dir / 'Bias' / 'mbias.fits'
        else:
            # Try to find master flat with various naming conventions
            flat_base_dir = base_dir / 'Flat'
            
            # Check for FlatWizard subdirectory structure first
            flat_wizard_dir = flat_base_dir / 'FlatWizard' / f'Flat{filter_name}'
            if flat_wizard_dir.exists():
                flat_search_dir = flat_wizard_dir
            else:
                flat_search_dir = flat_base_dir / f'Flat{filter_name}'
            
            # Try various naming conventions
            possible_names = [
                f'mflat{filter_name}.fits',
                f'mFlat{filter_name}.fits',
                f'm{filter_name}flat.fits',
                f'master{filter_name}flat.fits',
                f'masterFlat{filter_name}.fits',
                f'MasterFlat{filter_name}.fits',
            ]
            
            cal_path = None
            for name in possible_names:
                potential_path = flat_search_dir / name
                if potential_path.exists():
                    cal_path = potential_path
                    break
            
            if not cal_path:
                # Default to standard naming if nothing found
                cal_path = flat_search_dir / f'mflat{filter_name}.fits'
        
        if cal_path.exists():
            return cal_date, cal_path
        return None, None
        
    def calibrate_frame(self, science_path, bias_path=None, flat_path=None, output_path=None):
        """
        Calibrate a science frame with bias and flat.
        
        Args:
            science_path: Path to science FITS file
            bias_path: Path to master bias (or None)
            flat_path: Path to master flat (or None)
            output_path: Path for calibrated output
            
        Returns:
            True if successful, False otherwise
        """
        # Skip processing in dry-run mode
        if self.dry_run:
            if output_path:
                print(f"    [DRY RUN] Would calibrate and save to: {output_path.name}")
            return True
        
        try:
            with fits.open(science_path) as hdul:
                science_data = hdul[0].data.astype(np.float32)
                header = hdul[0].header.copy()
                
                # Bias subtraction
                if bias_path and bias_path.exists():
                    with fits.open(bias_path) as bias_hdul:
                        bias_data = bias_hdul[0].data.astype(np.float32)
                        science_data = science_data - bias_data
                        header['HISTORY'] = f'Bias subtracted: {bias_path.name}'
                
                # Flat division
                if flat_path and flat_path.exists():
                    with fits.open(flat_path) as flat_hdul:
                        flat_data = flat_hdul[0].data.astype(np.float32)
                        # Avoid division by zero
                        flat_data[flat_data == 0] = 1.0
                        science_data = science_data / flat_data
                        header['HISTORY'] = f'Flat corrected: {flat_path.name}'
                
                # Save calibrated frame
                if output_path:
                    hdu = fits.PrimaryHDU(science_data, header=header)
                    hdu.writeto(output_path, overwrite=True)
                    
            return True
        except Exception as e:
            print(f"    Error calibrating {science_path.name}: {e}")
            return False
            
    # Known telescope FOV heights in degrees, keyed by TELESCOP header value
    TELESCOPE_FOV = {
        'Wombat': 0.42,
        # Add more telescopes here as needed, e.g.:
        # 'MyScopeA': 1.0,
        # 'MyScopeB': 2.0,
    }

    def get_fov_from_fits(self, fits_file):
        """
        Read the TELESCOP keyword from a FITS header and return the known FOV
        height in degrees, or None if not recognised.
        """
        try:
            with fits.open(fits_file) as hdul:
                telescop = hdul[0].header.get('TELESCOP', '').strip()
            if telescop in self.TELESCOPE_FOV:
                fov = self.TELESCOPE_FOV[telescop]
                print(f"    Telescope '{telescop}' recognised — using FOV {fov}°")
                return fov
            elif telescop:
                print(f"    Warning: Telescope '{telescop}' not in FOV lookup table — ASTAP will auto-detect FOV")
        except Exception as e:
            print(f"    Warning: Could not read TELESCOP from FITS header: {e}")
        return None

    def plate_solve_astap(self, fits_file, fov_attempts=None, fov_height=None):
        """
        Plate solve a FITS file using ASTAP.
        
        Args:
            fits_file: Path to FITS file
            fov_attempts: List of search radius values to try in degrees (default: [10, 30])
            fov_height: Field of view height in degrees. If None, looks up from TELESCOP header, then ASTAP auto-detects.
            
        Returns:
            Dictionary with solution info
        """
        if fov_attempts is None:
            fov_attempts = [10, 30]  # Search radius attempts

        # If no FOV override provided, try to determine from FITS TELESCOP header
        if fov_height is None:
            fov_height = self.get_fov_from_fits(fits_file)

        if self.dry_run:
            print(f"    [DRY RUN] Would attempt plate solving with ASTAP for: {fits_file.name}")
            return {
                'success': False,
                'error_message': 'Skipped in dry-run mode',
                'timestamp': datetime.now().isoformat()
            }
        
        for fov in fov_attempts:
            cmd = [
                self.astap_path,
                '-f', str(fits_file),
                '-r', str(fov),
                '-update'  # Update FITS header with WCS solution
            ]
            
            # Add FOV height parameter if specified
            if fov_height is not None:
                if fov_height == 'auto':
                    cmd.extend(['-fov', 'auto'])
                else:
                    cmd.extend(['-fov', str(fov_height)])
            
            try:
                result = subprocess.run(
                    cmd,
                    capture_output=True,
                    text=True,
                    timeout=60
                )
                
                output = result.stdout + result.stderr
                
                if result.returncode == 0 and "Solution found:" in output:
                    # ASTAP updated the FITS header with WCS solution
                    # Read RA/Dec directly from the updated FITS header
                    try:
                        with fits.open(fits_file) as hdul:
                            header = hdul[0].header
                            
                            solution = {
                                'success': True,
                                'fov_deg': fov,
                                'timestamp': datetime.now().isoformat()
                            }
                            
                            # Read RA/Dec from FITS header (CRVAL1/CRVAL2)
                            if 'CRVAL1' in header and 'CRVAL2' in header:
                                solution['ra_deg'] = float(header['CRVAL1'])
                                solution['dec_deg'] = float(header['CRVAL2'])
                            
                            # Try to extract additional info from ASTAP output
                            time_match = re.search(r'Solved in ([\d.]+) sec', output)
                            if time_match:
                                solution['solve_time'] = float(time_match.group(1))
                            
                            stars_match = re.search(r'(\d+) stars', output)
                            if stars_match:
                                solution['num_stars'] = int(stars_match.group(1))
                            
                            mag_match = re.search(r'magnitude: ([\d.]+)', output)
                            if mag_match:
                                solution['faintest_mag'] = float(mag_match.group(1))
                            
                            return solution
                    except Exception as e:
                        print(f"    Warning: Could not read WCS from FITS header: {e}")
                        # Fall back to default solution
                        return {
                            'success': True,
                            'fov_deg': fov,
                            'timestamp': datetime.now().isoformat()
                        }
                    
            except subprocess.TimeoutExpired:
                print(f"    ASTAP timeout with FOV={fov}°")
            except Exception as e:
                print(f"    ASTAP error with FOV={fov}°: {e}")
        
        # All attempts failed
        return {
            'success': False,
            'error_message': f'Failed to solve with FOV attempts: {fov_attempts}',
            'timestamp': datetime.now().isoformat()
        }
        
    @staticmethod
    def _normalise_target_name(target_name):
        """Return a list of name variants to try against VSX.

        Handles known directory-naming conventions that differ from the VSX
        catalogue name, for example:

          ``G5586.00371``  →  ``GSC 05586-00371``
                    ``AACon``        →  ``AA Con``

        The original name is always included as the first attempt so that
        targets that are already in the correct VSX format succeed immediately.
        """
        import re
        variants = [target_name]

        # G<5-digit-group>.<5-digit-star>  →  GSC <5-digit-group>-<5-digit-star>
        m = re.fullmatch(r'G(\d{4,5})\.(\d{1,5})', target_name)
        if m:
            group = m.group(1).zfill(5)
            star  = m.group(2).zfill(5)
            gsc_name = f'GSC {group}-{star}'
            if gsc_name not in variants:
                variants.append(gsc_name)

        # Compact variable designation plus constellation abbreviation.
        m = re.fullmatch(r'([A-Z]{2})([A-Z][a-z]{2})', target_name)
        if m:
            spaced_name = f'{m.group(1)} {m.group(2)}'
            if spaced_name not in variants:
                variants.append(spaced_name)

        return variants

    def query_vsx(self, target_name):
        """
        Query AAVSO VSX for target information.
        
        Args:
            target_name: Name of the variable star
            
        Returns:
            Dictionary with target info or None if not found
        """
        import xml.etree.ElementTree as ET

        name_variants = self._normalise_target_name(target_name)

        for attempt_name in name_variants:
            result = self._query_vsx_single(attempt_name)
            if result is not None:
                if attempt_name != target_name:
                    print(f"    (Resolved '{target_name}' → '{attempt_name}' in VSX)")
                return result

        print(f"    ✗ Target not found in VSX (tried: {', '.join(name_variants)})")
        return None

    def _query_vsx_single(self, target_name):
        """Perform a single VSX API lookup for *target_name*.

        Returns the info dict on success, None if not found or on error
        (does not print a "not found" message — the caller does that).
        """
        import xml.etree.ElementTree as ET

        try:
            # VSX API endpoint - returns XML by default
            url = "https://vsx.aavso.org/index.php"
            params = {
                'view': 'api.object',
                'ident': target_name
            }
            
            response = requests.get(url, params=params, timeout=30)
            
            if response.status_code == 200:
                try:
                    # Parse XML response
                    root = ET.fromstring(response.text)
                    
                    if root.tag == 'VSXObject':
                        # Extract data from XML
                        vsx_data = {}
                        for child in root:
                            vsx_data[child.tag] = child.text
                        
                        # Get coordinates
                        ra_deg_str = vsx_data.get('RA2000')
                        dec_deg_str = vsx_data.get('Declination2000')
                        
                        if ra_deg_str and dec_deg_str:
                            # VSX returns RA/Dec as decimal degrees
                            try:
                                ra_deg = float(ra_deg_str)
                                dec_deg = float(dec_deg_str)
                            except (ValueError, TypeError):
                                print(f"    Warning: Could not parse coordinates for {vsx_data.get('Name')}")
                                return 'novsx'
                            
                            # Convert to HMS/DMS for display
                            coord = SkyCoord(ra=ra_deg*u.degree, dec=dec_deg*u.degree)
                            ra_hms = coord.ra.to_string(unit=u.hour, sep=':')
                            dec_dms = coord.dec.to_string(unit=u.degree, sep=':')
                            
                            # Parse magnitude values (format: "12.31 V" or "12.8" or "(0.3)")
                            mag_max_str = vsx_data.get('MaxMag', '')
                            mag_min_str = vsx_data.get('MinMag', '')
                            
                            # Extract numeric value from magnitude string
                            mag_max = None
                            mag_min = None
                            
                            try:
                                mag_min = float(mag_min_str.split()[0]) if mag_min_str else None
                            except (ValueError, IndexError):
                                mag_min = None
                            
                            # Handle MaxMag: could be absolute value or relative "(0.3)"
                            if mag_max_str:
                                if mag_max_str.strip().startswith('(') and mag_max_str.strip().endswith(')'):
                                    # Relative amplitude: MaxMag = MinMag + amplitude
                                    try:
                                        amplitude = float(mag_max_str.strip('()').split()[0])
                                        if mag_min is not None:
                                            mag_max = mag_min + amplitude
                                    except (ValueError, IndexError):
                                        mag_max = None
                                else:
                                    # Absolute magnitude value
                                    try:
                                        mag_max = float(mag_max_str.split()[0])
                                    except (ValueError, IndexError):
                                        mag_max = None
                            
                            return {
                                'name': vsx_data.get('Name'),
                                'auid': vsx_data.get('AUID'),
                                'ra_deg': ra_deg,
                                'dec_deg': dec_deg,
                                'ra_hms': ra_hms,
                                'dec_dms': dec_dms,
                                'var_type': vsx_data.get('VariabilityType'),
                                'period': vsx_data.get('Period'),
                                'mag_max': mag_max,
                                'mag_min': mag_min,
                                'mag_max_str': mag_max_str,
                                'mag_min_str': mag_min_str,
                                'epoch': vsx_data.get('Epoch')
                            }
                    
                    return None
                
                except ET.ParseError as e:
                    print(f"    Error parsing VSX response: {e}")
                    return None
            
            return None
            
        except Exception as e:
            print(f"    Error querying VSX for {target_name}: {e}")
            return None

    def calculate_time_and_airmass(self, fits_file, target_ra, target_dec, observatory_location=None):
        """
        Calculate observation time (JD, HJD) and airmass from FITS header.
        
        Args:
            fits_file: Path to FITS file
            target_ra: Target RA in degrees
            target_dec: Target Dec in degrees
            observatory_location: EarthLocation object (default: use header or estimate)
            
        Returns:
            Dictionary with time and airmass info
        """
        try:
            with fits.open(fits_file) as hdul:
                header = hdul[0].header
                
                # Get observation time from header
                if 'DATE-OBS' in header:
                    obs_time_str = header['DATE-OBS']
                    # Handle various formats
                    if 'T' not in obs_time_str and 'TIME-OBS' in header:
                        obs_time_str = obs_time_str + 'T' + header['TIME-OBS']
                elif 'JD' in header:
                    obs_time = Time(header['JD'], format='jd')
                else:
                    print(f"    Warning: No time information in FITS header")
                    return None
                
                if 'obs_time_str' in locals():
                    obs_time = Time(obs_time_str, format='isot', scale='utc')
                
                # Get or estimate observatory location
                if observatory_location is None:
                    # Try to get from header
                    if all(k in header for k in ['SITELAT', 'SITELONG', 'SITEELEV']):
                        observatory_location = EarthLocation(
                            lat=header['SITELAT'] * u.deg,
                            lon=header['SITELONG'] * u.deg,
                            height=header['SITEELEV'] * u.m
                        )
                    else:
                        # Use a default location (needs to be configured)
                        print(f"    Warning: No site coordinates in header, using default")
                        # Default to Greenwich as placeholder
                        observatory_location = EarthLocation(lat=51.4778*u.deg, lon=0*u.deg, height=0*u.m)
                
                # Calculate JD and HJD
                jd = obs_time.jd
                
                # Heliocentric correction
                target_coord = SkyCoord(ra=target_ra*u.deg, dec=target_dec*u.deg, frame='icrs')
                ltt_helio = obs_time.light_travel_time(target_coord, kind='heliocentric', location=observatory_location)
                hjd = (obs_time + ltt_helio).jd
                
                # Calculate airmass
                altaz_frame = AltAz(obstime=obs_time, location=observatory_location)
                target_altaz = target_coord.transform_to(altaz_frame)
                
                # Airmass using simple sec(z) approximation
                zenith_angle = 90 - target_altaz.alt.deg
                if zenith_angle < 90:
                    airmass = 1.0 / np.cos(np.radians(zenith_angle))
                else:
                    airmass = 99.0  # Below horizon
                
                return {
                    'jd': jd,
                    'hjd': hjd,
                    'airmass': airmass,
                    'altitude': target_altaz.alt.deg,
                    'azimuth': target_altaz.az.deg,
                    'obs_time': obs_time.isot
                }
                
        except Exception as e:
            print(f"    Error calculating time/airmass: {e}")
            return None
            
    def get_fov_from_wcs(self, fits_file):
        """
        Extract field of view from FITS WCS solution.
        
        Args:
            fits_file: Path to FITS file with WCS
            
        Returns:
            FOV in arcminutes or None
        """
        try:
            with fits.open(fits_file) as hdul:
                header = hdul[0].header
                
                # Try to get pixel scale from CD matrix or CDELT
                if 'CD1_1' in header and 'CD2_2' in header:
                    pixel_scale = np.sqrt(header['CD1_1']**2 + header['CD1_2']**2) * 3600  # arcsec/pixel
                elif 'CDELT1' in header:
                    pixel_scale = abs(header['CDELT1']) * 3600  # arcsec/pixel
                else:
                    return None
                
                # Get image dimensions
                naxis1 = header.get('NAXIS1', 0)
                naxis2 = header.get('NAXIS2', 0)
                
                if naxis1 > 0 and naxis2 > 0:
                    # FOV is diagonal of the image
                    diagonal_pixels = np.sqrt(naxis1**2 + naxis2**2)
                    fov_arcsec = diagonal_pixels * pixel_scale
                    fov_arcmin = fov_arcsec / 60.0
                    return fov_arcmin
                    
        except Exception as e:
            print(f"    Error extracting FOV: {e}")
        
        return None
        
    def query_vsp_photometry(self, target_ra, target_dec, fov_arcmin, target_name=None):
        """
        Query AAVSO VSP for comparison stars.
        
        Args:
            target_ra: Target RA in degrees
            target_dec: Target Dec in degrees  
            fov_arcmin: Field of view in arcminutes
            target_name: Optional target name
            
        Returns:
            List of comparison stars or None if query fails
        """
        try:
            # VSP API endpoint
            url = "https://apps.aavso.org/vsp/api/chart/"
            
            # Preserve the caller-provided FOV value as-is. The VSP endpoint
            # expects the chart field size in arcminutes, and the pipeline
            # already tracks this value in arcminutes from FITS/WCS metadata.
            fov_value = fov_arcmin if fov_arcmin is not None else 1.0

            params = {
                'fov': fov_value,
                'maglimit': 14.5
            }

            if target_name:
                params['star'] = self._normalise_target_name(target_name)[-1]
            else:
                params['ra'] = target_ra
                params['dec'] = target_dec
            
            print(f"    Querying VSP for comparison stars...")

            headers = {
                'Accept': 'application/json',
                'User-Agent': 'WombatPipeline/1.0'
            }
            response = requests.get(url, params=params, headers=headers, timeout=60)
            
            if response.status_code == 200:
                data = response.json()
                
                if 'photometry' in data:
                    comp_stars = []
                    
                    # All stars in the photometry array are comparison stars
                    for star in data['photometry']:
                        # Parse RA/Dec from sexagesimal to decimal degrees
                        ra_str = star.get('ra', '')
                        dec_str = star.get('dec', '')
                        
                        try:
                            # Parse RA (HH:MM:SS.SS) to degrees
                            ra_parts = ra_str.split(':')
                            ra_decimal = (float(ra_parts[0]) + float(ra_parts[1]) / 60 + float(ra_parts[2]) / 3600) * 15
                            
                            # Parse Dec (DD:MM:SS.S)
                            # Must derive sign from the string, not from float(dec_parts[0]),
                            # because -00° parses as -0.0 which compares equal to +0.0 and
                            # drops the minus sign when displayed.
                            dec_parts = dec_str.split(':')
                            dec_sign = -1 if dec_str.startswith('-') else 1
                            dec_decimal = dec_sign * (abs(float(dec_parts[0])) + float(dec_parts[1]) / 60 + float(dec_parts[2]) / 3600)
                        except (ValueError, IndexError):
                            print(f"      Warning: Could not parse coordinates for star {star.get('auid')}")
                            continue
                        
                        comp_star = {
                            'auid': star.get('auid'),
                            'label': star.get('label'),
                            'ra': ra_decimal,
                            'dec': dec_decimal,
                            'chart_id': data.get('chartid'),
                            'bands': {}  # Store original band magnitudes for transformation
                        }
                        
                        # Extract magnitudes from bands array
                        # VSP structure: 'bands': [{'band': 'V', 'mag': 11.908, 'error': 0.029}, ...]
                        for band_data in star.get('bands', []):
                            band = band_data.get('band')
                            mag = band_data.get('mag')
                            err = band_data.get('error')
                            
                            if band and mag is not None:
                                # Store in bands dict for transformation
                                comp_star['bands'][band] = mag
                                
                                # Map VSP band names to our convention
                                # V, B, Rc, Ic → mag_v, mag_b, mag_r, mag_i
                                band_map = {'V': 'v', 'B': 'b', 'Rc': 'r', 'Ic': 'i'}
                                our_band = band_map.get(band, band.lower())
                                
                                comp_star[f'mag_{our_band}'] = mag
                                if err is not None:
                                    comp_star[f'mag_{our_band}_error'] = err
                        
                        comp_stars.append(comp_star)
                    
                    print(f"    ✓ Found {len(comp_stars)} comparison stars from VSP chart {data.get('chartid')}")
                    return comp_stars
            
            print(f"    ✗ VSP query failed (status {response.status_code})")
            return 'novsp'  # Service unavailable
            
        except Exception as e:
            print(f"    ✗ Error querying VSP: {e}")
            return 'novsp'  # Network error or service down
    
    def filter_comparison_stars(self, comp_stars, fits_file, vsx_info, filter_name='V'):
        """
        Filter comparison stars by image bounds and magnitude range (Phase 5).
        
        Args:
            comp_stars: List of comparison stars from VSP
            fits_file: Path to FITS file (for WCS and image dimensions)
            vsx_info: VSX target information (with mag_min, mag_max)
            filter_name: Filter to use for magnitude comparison (V, B, R, I)
            
        Returns:
            Filtered list of comparison stars, or empty list if none suitable
        """
        if not comp_stars or comp_stars == 'novsp':
            return []
        
        try:
            # Open FITS file to get WCS and image dimensions
            with fits.open(fits_file) as hdul:
                header = hdul[0].header
                
                # Get image dimensions
                naxis1 = header.get('NAXIS1')  # Width
                naxis2 = header.get('NAXIS2')  # Height
                
                if not naxis1 or not naxis2:
                    print("    Warning: Cannot determine image dimensions")
                    return []
                
                # Try to create WCS object
                try:
                    from astropy.wcs import WCS
                    wcs = WCS(header)
                except Exception as e:
                    print(f"    Warning: Cannot create WCS from header: {e}")
                    return []
            
            # Magnitude range: 1.5 mag brighter than min (brightest), 1.5 mag fainter than max (faintest)
            # Variable mag range is max (bright) to min (faint), so:
            if vsx_info.get('mag_max') is not None and vsx_info.get('mag_min') is not None:
                mag_bright_limit = vsx_info['mag_max'] - 1.5  # Don't use stars brighter than this
                mag_faint_limit = vsx_info['mag_min'] + 1.5   # Don't use stars fainter than this
                print(f"    Filtering comp stars: mag range {mag_bright_limit:.1f} - {mag_faint_limit:.1f}")
            else:
                # No magnitude limits available - use wide range
                mag_bright_limit = 8.0
                mag_faint_limit = 18.0
                print(f"    Warning: No VSX magnitude limits, using default range {mag_bright_limit:.1f} - {mag_faint_limit:.1f}")
            
            filtered_stars = []
            mag_key = f'mag_{filter_name.lower()}'
            
            for star in comp_stars:
                # Check if star has magnitude in this filter
                star_mag = star.get(mag_key)
                if star_mag is None:
                    continue
                
                # Filter by magnitude range
                if star_mag < mag_bright_limit or star_mag > mag_faint_limit:
                    continue
                
                # Convert RA/Dec to pixel coordinates
                try:
                    ra = star['ra']
                    dec = star['dec']
                    
                    # WCS world_to_pixel expects (ra, dec) in degrees
                    pixel_coords = wcs.world_to_pixel_values(ra, dec)
                    x, y = pixel_coords[0], pixel_coords[1]
                    
                    # Check if within image bounds (with small margin)
                    margin = 50  # pixels from edge
                    if (x < margin or x > naxis1 - margin or 
                        y < margin or y > naxis2 - margin):
                        continue
                    
                    # Star passed all filters
                    star['pixel_x'] = x
                    star['pixel_y'] = y
                    filtered_stars.append(star)
                    
                except Exception as e:
                    print(f"      Warning: Could not convert coords for star {star.get('auid')}: {e}")
                    continue
            
            print(f"    ✓ {len(filtered_stars)}/{len(comp_stars)} comp stars passed filters")
            return filtered_stars
            
        except Exception as e:
            print(f"    ✗ Error filtering comparison stars: {e}")
            return []
    
    def select_check_star(self, comp_stars, vsx_info, filter_name='V'):
        """
        Select check star (T2) from comparison stars based on proximity to variable.
        The check star should be closest in both position and magnitude to the variable.
        
        Args:
            comp_stars: List of filtered comparison stars (with pixel_x, pixel_y)
            vsx_info: VSX target information (with ra_deg, dec_deg, mag_max, mag_min)
            filter_name: Filter to use for magnitude comparison
            
        Returns:
            Dict with 'check_star' (T2) and 'comp_stars' (C3..N), or None if no suitable stars
        """
        if not comp_stars or len(comp_stars) == 0:
            return None
        
        try:
            # Get variable star properties
            var_ra = vsx_info.get('ra_deg') or vsx_info.get('ra') or 0
            var_dec = vsx_info.get('dec_deg') or vsx_info.get('dec') or 0
            mag_max = vsx_info.get('mag_max') or 12.0
            mag_min = vsx_info.get('mag_min') or 12.0
            var_mag = (mag_max + mag_min) / 2.0  # Mean magnitude
            
            mag_key = f'mag_{filter_name.lower()}'
            
            # Calculate combined distance metric for each comp star
            # Distance metric = spatial_distance (arcsec) + magnitude_difference * scaling_factor
            # Scale magnitude difference to be comparable to arcsec (1 mag ~ 60 arcsec)
            best_star = None
            best_metric = float('inf')
            
            for star in comp_stars:
                # Skip if no magnitude in this filter
                star_mag = star.get(mag_key)
                if star_mag is None:
                    continue
                
                # Calculate spatial separation in arcsec
                from astropy.coordinates import SkyCoord
                import astropy.units as u
                
                var_coord = SkyCoord(ra=var_ra*u.degree, dec=var_dec*u.degree)
                star_coord = SkyCoord(ra=star['ra']*u.degree, dec=star['dec']*u.degree)
                spatial_sep = var_coord.separation(star_coord).arcsecond
                
                # Calculate magnitude difference
                mag_diff = abs(star_mag - var_mag)
                
                # Combined metric: weight spatial and magnitude equally
                # Use scaling: 1 mag difference ~ 60 arcsec separation
                metric = spatial_sep + (mag_diff * 60.0)
                
                if metric < best_metric:
                    best_metric = metric
                    best_star = star
                    best_spatial_sep = spatial_sep
            
            if best_star is None:
                return None
            
            # Prepare result
            check_star = best_star.copy()
            # Preserve original AAVSO label from VSP chart
            check_star['aavso_label'] = best_star.get('label', 'NA')
            check_star['label'] = 'T2'
            
            # Label remaining stars as C3, C4, ...
            comp_list = []
            comp_index = 3
            for star in comp_stars:
                if star['auid'] != check_star['auid']:
                    labeled_star = star.copy()
                    labeled_star['label'] = f'C{comp_index}'
                    comp_list.append(labeled_star)
                    comp_index += 1
            
            print(f"    ✓ Selected check star T2: {check_star['auid']}")
            print(f"      Position: RA={check_star['ra']:.5f}, Dec={check_star['dec']:.5f}")
            print(f"      Magnitude: {check_star.get(mag_key, 'N/A')}")
            print(f"      Separation from variable: {best_spatial_sep:.1f} arcsec")
            print(f"    ✓ {len(comp_list)} additional comp stars labeled C3-C{comp_index-1}")
            
            return {
                'check_star': check_star,
                'comp_stars': comp_list
            }
            
        except Exception as e:
            print(f"    ✗ Error selecting check star: {e}")
            import traceback
            traceback.print_exc()
            return None
    
    def perform_aperture_photometry(self, fits_files, stars_dict, vsx_info, aperture_params, filter_name='V', output_file=None):
        """
        Perform aperture photometry on all stars across all images.
        
        Args:
            fits_files: List of FITS file paths
            stars_dict: Dict with 'check_star' (T2), 'comp_stars' (C3-CN)
            vsx_info: VSX target information
            aperture_params: Dict with aperture_radius, annulus_inner, annulus_outer, fwhm
            filter_name: Filter used (for output naming)
            output_file: Optional output file path (default: auto-generated)
            
        Returns:
            Path to output .tbl file or None on error
        """
        try:
            # Prepare star list: T1 (variable), T2 (check), C3-CN (comps)
            all_stars = []
            
            # T1: Variable star
            var_star = {
                'label': 'T1',
                'ra': vsx_info.get('ra_deg'),
                'dec': vsx_info.get('dec_deg'),
                'auid': vsx_info.get('auid'),
                'name': vsx_info.get('name')
            }
            all_stars.append(var_star)
            
            # T2: Check star
            check_star = stars_dict['check_star'].copy()
            all_stars.append(check_star)
            
            # C3-CN: Comparison stars
            for comp in stars_dict['comp_stars']:
                all_stars.append(comp)
            
            print(f"\n    Performing aperture photometry on {len(all_stars)} stars across {len(fits_files)} images...")
            print(f"    Apertures: r={aperture_params['aperture_radius']:.0f} px, annulus: {aperture_params['annulus_inner']:.0f}-{aperture_params['annulus_outer']:.0f} px")
            
            # Observatory location - try to get from FITS header, fall back to Kitt Peak
            observatory = None
            try:
                with fits.open(fits_files[0]) as hdul:
                    header = hdul[0].header
                    if all(k in header for k in ['SITELAT', 'SITELONG', 'SITEELEV']):
                        observatory = EarthLocation(
                            lat=header['SITELAT'] * u.deg,
                            lon=header['SITELONG'] * u.deg,
                            height=header['SITEELEV'] * u.m
                        )
                        print(f"    Using observatory location from FITS header: lat={header['SITELAT']:.2f}°, lon={header['SITELONG']:.2f}°, elev={header['SITEELEV']:.0f}m")
            except Exception as e:
                print(f"    Warning: Could not read observatory location from FITS header: {e}")
            
            if observatory is None:
                # Default fallback
                observatory = EarthLocation.of_site('Kitt Peak')
                print(f"    Warning: Using default Kitt Peak location - airmass calculations may be incorrect!")
            
            # Photometry results for all images
            phot_table_rows = []
            
            _gain_logged = False  # Print gain/readnoise once per target
            for img_num, fits_file in enumerate(sorted(fits_files), 1):
                print(f"    Processing {img_num}/{len(fits_files)}: {fits_file.name}")
                
                try:
                    with fits.open(fits_file) as hdul:
                        data = hdul[0].data.astype(float)
                        header = hdul[0].header
                        wcs = WCS(header)
                        
                        # Get observation time and calculate JD, HJD, BJD
                        obs_time_str = header.get('DATE-OBS') or header.get('DATE-AVG')
                        if obs_time_str:
                            obs_time = Time(obs_time_str, format='isot', scale='utc')
                        else:
                            obs_time = Time(header.get('MJD-OBS', 0), format='mjd', scale='utc')
                        
                        jd_utc = obs_time.jd
                        
                        # Calculate HJD and BJD for target position
                        target_coord = SkyCoord(ra=vsx_info['ra_deg']*u.deg, dec=vsx_info['dec_deg']*u.deg)
                        ltt_bary = obs_time.light_travel_time(target_coord, 'barycentric', location=observatory)
                        ltt_helio = obs_time.light_travel_time(target_coord, 'heliocentric', location=observatory)
                        
                        bjd_tdb = (obs_time.tdb + ltt_bary).jd
                        hjd_utc = (obs_time.utc + ltt_helio).jd
                        
                        # Calculate airmass
                        altaz = target_coord.transform_to(AltAz(obstime=obs_time, location=observatory))
                        airmass = altaz.secz.value
                        altitude = altaz.alt.deg
                        
                        # Get exposure time and other metadata
                        exptime = header.get('EXPTIME', header.get('EXPOSURE', 0))
                        ccd_temp = header.get('CCD-TEMP', header.get('SET-TEMP', -999))
                        
                        # Convert star RA/Dec to pixel positions and perform photometry
                        row_data = {
                            'Label': fits_file.name,
                            'slice': img_num,
                            'Saturated': 0,  # Could check for saturation
                            'J.D.-2400000': jd_utc - 2400000,
                            'JD_UTC': jd_utc,
                            'JD_SOBS': jd_utc,  # Start of observation
                            'HJD_UTC': hjd_utc,
                            'BJD_TDB': bjd_tdb,
                            'AIRMASS': airmass,
                            'ALT_OBJ': altitude,
                            'CCD-TEMP': ccd_temp,
                            'EXPTIME': exptime,
                            'EXPOSURE': exptime,
                            'RAOBJ2K': vsx_info['ra_deg'] / 15.0,  # Convert to hours
                            'DECOBJ2K': vsx_info['dec_deg'],
                            'FWHM_Mean': aperture_params['fwhm'],
                            'Source_Radius': aperture_params['aperture_radius'],
                            'Sky_Rad(min)': aperture_params['annulus_inner'],
                            'Sky_Rad(max)': aperture_params['annulus_outer']
                        }
                        
                        # Perform photometry on each star
                        for star in all_stars:
                            label = star['label']
                            
                            # Convert RA/Dec to pixel coordinates via WCS (initial position)
                            pixel_coords = wcs.world_to_pixel_values(star['ra'], star['dec'])
                            x_wcs, y_wcs = float(pixel_coords[0]), float(pixel_coords[1])

                            # Centroid refinement: fit within a box of ~3×FWHM centred on
                            # the WCS position.  Fall back to the WCS position if the fit
                            # fails or the centroid wanders more than one FWHM away.
                            CENTROID_BOX = max(int(aperture_params['fwhm'] * 3), 9)
                            half = CENTROID_BOX // 2
                            x0, y0 = int(round(x_wcs)), int(round(y_wcs))
                            x_lo = max(x0 - half, 0)
                            x_hi = min(x0 + half + 1, data.shape[1])
                            y_lo = max(y0 - half, 0)
                            y_hi = min(y0 + half + 1, data.shape[0])
                            centroid_ok = False
                            x, y = x_wcs, y_wcs  # default
                            if x_hi > x_lo and y_hi > y_lo:
                                try:
                                    import warnings
                                    cutout_c = data[y_lo:y_hi, x_lo:x_hi].copy()
                                    # Subtract a simple background estimate so faint stars
                                    # don't get pulled toward the box edge
                                    cutout_c -= np.median(cutout_c)
                                    with warnings.catch_warnings():
                                        warnings.filterwarnings(
                                            'ignore',
                                            message='.*quadratic fit does not have a maximum.*',
                                            module='photutils'
                                        )
                                        warnings.filterwarnings(
                                            'ignore',
                                            message='.*maximum value is at the edge.*',
                                            module='photutils'
                                        )
                                        cx, cy = centroid_quadratic(cutout_c)
                                    # Reject if the fit landed on the cutout edge (no real
                                    # quadratic maximum was found — photutils returns the
                                    # edge pixel position in that case)
                                    cutout_h, cutout_w = cutout_c.shape
                                    at_edge = (cx < 0.5 or cx > cutout_w - 1.5 or
                                               cy < 0.5 or cy > cutout_h - 1.5)
                                    if at_edge:
                                        raise ValueError("centroid at cutout edge")
                                    # cx, cy are relative to the cutout origin
                                    x_cen = x_lo + cx
                                    y_cen = y_lo + cy
                                    # Accept only if centroid is within 1 FWHM of WCS pos
                                    shift = np.hypot(x_cen - x_wcs, y_cen - y_wcs)
                                    if shift <= aperture_params['fwhm']:
                                        x, y = x_cen, y_cen
                                        centroid_ok = True
                                except Exception:
                                    pass  # fall through to WCS position
                            
                            # Create apertures at (possibly refined) position
                            position = [(x, y)]
                            aperture = CircularAperture(position, r=aperture_params['aperture_radius'])
                            annulus = CircularAnnulus(position, 
                                                     r_in=aperture_params['annulus_inner'],
                                                     r_out=aperture_params['annulus_outer'])
                            
                            # Perform aperture photometry
                            phot = aperture_photometry(data, aperture)
                            annulus_phot = aperture_photometry(data, annulus)
                            
                            # Calculate sky background per pixel
                            sky_per_pixel = annulus_phot['aperture_sum'][0] / annulus.area
                            
                            # Sky-subtracted source flux
                            source_minus_sky = phot['aperture_sum'][0] - (sky_per_pixel * aperture.area)
                            
                            # Calculate error (Poisson + readnoise)
                            # Simplified error model - should include gain, readnoise from header
                            gain = header.get('GAIN', 1.0)
                            readnoise = header.get('RDNOISE', 5.0)
                            if not _gain_logged:
                                print(f"      Camera: GAIN={gain} e-/ADU, RDNOISE={readnoise} e-  "
                                      f"(aperture r={aperture_params['aperture_radius']:.0f}px, "
                                      f"annulus {aperture_params['annulus_inner']:.0f}-"
                                      f"{aperture_params['annulus_outer']:.0f}px, "
                                      f"FWHM={aperture_params['fwhm']:.2f}px)")
                                _gain_logged = True

                            # Error in source flux
                            n_pix_source = aperture.area
                            n_pix_sky = annulus.area

                            # Standard CCD photometric error formula (Merline & Howell 1995)
                            # All terms in ADU; gain in e-/ADU; readnoise in electrons.
                            # σ² = N_src/g + n_pix*(1 + n_pix/n_sky)*(sky_per_pix/g + (ron/g)²)
                            sky_sampling_factor = 1.0 + n_pix_source / n_pix_sky
                            ron_adu = readnoise / gain  # readnoise in ADU
                            source_error = np.sqrt(
                                max(source_minus_sky, 0.0) / gain +   # Source Poisson (use net counts)
                                n_pix_source * sky_sampling_factor * (
                                    sky_per_pixel / gain +             # Sky Poisson per source pixel
                                    ron_adu ** 2                       # Readnoise per pixel
                                )
                            )
                            
                            # Instrumental magnitude
                            if source_minus_sky > 0:
                                source_amag = -2.5 * np.log10(source_minus_sky)
                                source_amag_err = 1.0857 * source_error / source_minus_sky  # 1.0857 = 2.5/ln(10)
                                snr = source_minus_sky / source_error
                            else:
                                source_amag = 99.999
                                source_amag_err = 9.999
                                snr = 0.0
                            
                            # Get peak value in source aperture
                            cutout_size = int(aperture_params['aperture_radius']) + 2
                            x_int, y_int = int(x), int(y)
                            if (y_int - cutout_size >= 0 and y_int + cutout_size < data.shape[0] and
                                x_int - cutout_size >= 0 and x_int + cutout_size < data.shape[1]):
                                cutout = data[y_int-cutout_size:y_int+cutout_size+1, 
                                             x_int-cutout_size:x_int+cutout_size+1]
                                peak_value = np.max(cutout)
                                mean_value = np.mean(cutout)
                            else:
                                peak_value = 0
                                mean_value = 0
                            
                            # Store measurements for this star
                            row_data[f'X(IJ)_{label}'] = x
                            row_data[f'Y(IJ)_{label}'] = y
                            row_data[f'X_WCS_{label}'] = x_wcs   # raw WCS position for comparison
                            row_data[f'Y_WCS_{label}'] = y_wcs
                            row_data[f'Centroid_OK_{label}'] = int(centroid_ok)
                            row_data[f'X(FITS)_{label}'] = x + 1  # FITS is 1-indexed
                            row_data[f'Y(FITS)_{label}'] = y + 1
                            row_data[f'RA_{label}'] = star['ra'] / 15.0  # Convert to hours
                            row_data[f'DEC_{label}'] = star['dec']
                            row_data[f'Source-Sky_{label}'] = source_minus_sky
                            row_data[f'Source_Error_{label}'] = source_error
                            row_data[f'Source_AMag_{label}'] = source_amag
                            row_data[f'Source_AMag_Err_{label}'] = source_amag_err
                            row_data[f'Source_SNR_{label}'] = snr
                            row_data[f'Peak_{label}'] = peak_value
                            row_data[f'Mean_{label}'] = mean_value
                            row_data[f'Sky/Pixel_{label}'] = sky_per_pixel
                            row_data[f'N_Src_Pixels_{label}'] = int(n_pix_source)
                            row_data[f'N_Sky_Pixels_{label}'] = int(n_pix_sky)
                            row_data[f'FWHM_{label}'] = aperture_params['fwhm']
                            row_data[f'Width_{label}'] = aperture_params['fwhm']
                            row_data[f'X-Width_{label}'] = aperture_params['fwhm']
                            row_data[f'Y-Width_{label}'] = aperture_params['fwhm']
                            row_data[f'Angle_{label}'] = 0.0
                            row_data[f'Roundness_{label}'] = 1.0
                        
                        # Calculate relative fluxes (normalized to sum of comparison stars)
                        comp_labels = [s['label'] for s in all_stars if s['label'].startswith('C')]
                        total_comp_flux = sum(row_data[f'Source-Sky_C{i}'] for i in range(3, 3+len(comp_labels)))
                        total_comp_error = np.sqrt(sum(row_data[f'Source_Error_C{i}']**2 for i in range(3, 3+len(comp_labels))))
                        
                        row_data['tot_C_cnts'] = total_comp_flux
                        row_data['tot_C_err'] = total_comp_error
                        
                        for star in all_stars:
                            label = star['label']
                            source_flux = row_data[f'Source-Sky_{label}']
                            source_err = row_data[f'Source_Error_{label}']
                            
                            if total_comp_flux > 0:
                                rel_flux = source_flux / total_comp_flux
                                rel_flux_err = rel_flux * np.sqrt(
                                    (source_err / source_flux)**2 + (total_comp_error / total_comp_flux)**2
                                )
                                rel_flux_snr = rel_flux / rel_flux_err if rel_flux_err > 0 else 0
                            else:
                                rel_flux = 0
                                rel_flux_err = 0
                                rel_flux_snr = 0
                            
                            row_data[f'rel_flux_{label}'] = rel_flux
                            row_data[f'rel_flux_err_{label}'] = rel_flux_err
                            row_data[f'rel_flux_SNR_{label}'] = rel_flux_snr
                        
                        phot_table_rows.append(row_data)
                        
                except Exception as e:
                    print(f"      Warning: Failed to process {fits_file.name}: {e}")
                    import traceback
                    traceback.print_exc()
                    continue
            
            if not phot_table_rows:
                print(f"    ✗ No images successfully processed")
                return None
            
            print(f"    ✓ Aperture photometry complete for {len(phot_table_rows)} images")
            
            # Generate output table file
            if output_file is None:
                # Auto-generate filename: AUID_DATE_phot.tbl
                date_str = datetime.now().strftime('%Y%m%d')
                auid = vsx_info.get('auid', 'unknown').replace('-', '')
                output_file = Path(f"{auid}_{date_str}_phot.tbl")
            
            # Write photometry table in TSV format
            self._write_photometry_table(output_file, phot_table_rows, all_stars)
            
            print(f"    ✓ Photometry table written to: {output_file}")
            return output_file
            
        except Exception as e:
            print(f"    ✗ Error in aperture photometry: {e}")
            import traceback
            traceback.print_exc()
            return None
    
    def create_aavso_report(self, photometry_table_file, obscode, chart_id=None, variable_auid=None, check_star_label=None, notes="", date_type='HJD', obstype='CCD'):
        """
        Create AAVSO Variable Star Report from photometry table.
        
        Args:
            photometry_table_file: Path to .tbl photometry file
            obscode: AAVSO observer code (e.g., 'KSCA')
            chart_id: VSP chart identifier (from query_vsp_photometry)
            variable_auid: AAVSO UID for the variable star (e.g., '000-BFX-571')
            check_star_label: AAVSO chart label for check star (e.g., '105')
            notes: Observing conditions notes
            date_type: 'JD' or 'HJD' (default: 'HJD')
            obstype: 'CCD' or 'DSLR' (default: 'CCD')
            
        Returns:
            Path to AAVSO report file or None on error
        """
        try:
            from datetime import datetime
            
            print(f"\n    Creating AAVSO Variable Star Report...")
            print(f"    Observer Code: {obscode}")
            print(f"    Date Type: {date_type}")
            
            # Read photometry table
            with open(photometry_table_file, 'r') as f:
                lines = f.readlines()
            
            if len(lines) < 2:
                print(f"    ✗ Empty or invalid photometry table")
                return None
            
            # Parse header
            header = lines[0].strip().split('\t')
            
            # Create column index map
            col_idx = {col: i for i, col in enumerate(header)}
            
            # Extract metadata from table
            filter_used = 'V'  # Default, could extract from filename or table
            target_name = None
            
            # Try to extract target name from filename (format: AUID_DATE_phot.tbl)
            table_path = Path(photometry_table_file)
            name_parts = table_path.stem.split('_')
            if len(name_parts) >= 2:
                # First part might be AUID or target name
                target_name = name_parts[0]
            
            # Use variable_auid if provided, otherwise fall back to extracted target_name
            if variable_auid:
                star_identifier = variable_auid
                print(f"    Using AAVSO UID: {star_identifier}")
            elif target_name:
                star_identifier = target_name
                print(f"    Using target name: {star_identifier}")
            else:
                print(f"    ✗ Cannot determine star identifier from file or parameters")
                return None
            
            # AAVSO Extended Format specification
            TYPE = "Extended"
            SOFTWARE = f"AstroImageJ Python Pipeline"
            DELIM = ","
            
            # Determine date column based on date_type
            if date_type == 'HJD':
                date_col = 'HJD_UTC'
            elif date_type == 'BJD':
                date_col = 'BJD_TDB'
            else:  # JD
                date_col = 'JD_UTC'
            
            # Verify required columns exist
            required_cols = [date_col, 'AIRMASS', 'EXPTIME', 'Source_AMag_Err_T1']
            
            # Check if transformed magnitudes are available
            use_transformed = 'V_std_T1' in col_idx and 'V_std_T2' in col_idx

            if use_transformed:
                print(f"    Using transformed standard magnitudes")
                required_cols.append('V_std_T1')
                # Use transformed error when available, fall back to instrumental
                merr_col = 'V_std_Err_T1' if 'V_std_Err_T1' in col_idx else 'Source_AMag_Err_T1'
                required_cols.append(merr_col)
                trans_flag = "YES"
            else:
                print(f"    Using instrumental magnitudes (no transformation available)")
                required_cols.append('Source_AMag_T1')
                merr_col = 'Source_AMag_Err_T1'
                trans_flag = "NO"
            
            missing_cols = [col for col in required_cols if col not in col_idx]
            if missing_cols:
                print(f"    ✗ Missing required columns: {missing_cols}")
                return None
            
            # Determine check star (T2) and comparison stars
            # Check star is T2
            check_star_amag_col = 'Source_AMag_T2'
            check_star_sky_col = 'Source-Sky_T2'
            
            # Find comparison stars (C3, C4, C5, ...)
            comp_star_cols = [col for col in header if col.startswith('Source-Sky_C')]
            n_comp_stars = len(comp_star_cols)
            
            print(f"    Found {n_comp_stars} comparison stars")
            
            # Check star information (from VSP query - stored in database)
            # Use provided check_star_label if available, otherwise default to "T2"
            if not check_star_label:
                check_star_label = "T2"
            check_star_cat_mag = "NA"
            check_star_cat_mag_err = "NA"
            
            # Determine if using ensemble or single comparison star
            if n_comp_stars == 1:
                # Single comparison star
                comp_label = comp_star_cols[0].replace('Source-Sky_', '')
                use_ensemble = False
            else:
                # Ensemble of comparison stars
                use_ensemble = True
                comp_label = "ENSEMBLE"
            
            # Generate output filename
            timestamp = datetime.now().strftime('%Y%m%d-%Hh%Mm%Ss')
            # Use target_name in filename (more readable than AUID)
            output_file = Path(f"AAVSO_Report_{target_name}_{date_type}_{timestamp}.txt")
            
            if self.dry_run:
                print(f"    [DRY RUN] Would create AAVSO report: {output_file}")
                return output_file
            
            # Write AAVSO report
            with open(output_file, 'w') as f:
                # Write header keywords
                f.write(f"#TYPE={TYPE}\n")
                f.write(f"#OBSCODE={obscode}\n")
                f.write(f"#SOFTWARE={SOFTWARE}\n")
                f.write(f"#DELIM={DELIM}\n")
                f.write(f"#DATE={date_type}\n")
                f.write(f"#OBSTYPE={obstype}\n")
                
                # Write data header
                data_header = "#NAME,DATE,MAG,MERR,FILT,TRANS,MTYPE,CNAME,CMAG,KNAME,KMAG,AMASS,GROUP,CHART,NOTES"
                f.write(data_header + "\n")
                
                # Write data rows
                n_rows = 0
                for line in lines[1:]:  # Skip header
                    if not line.strip():
                        continue
                    
                    values = line.strip().split('\t')
                    
                    # DATE: JD/HJD/BJD with appropriate precision
                    date_value = f"{float(values[col_idx[date_col]]):.6f}"
                    
                    # MAG: Target magnitude (3 decimal places)
                    if use_transformed:
                        # Use calibrated standard magnitude
                        try:
                            mag_value = float(values[col_idx['V_std_T1']])
                            mag = f"{mag_value:.3f}"
                        except (ValueError, KeyError):
                            continue  # Skip row if transformed mag not available
                    else:
                        # Use instrumental magnitude
                        mag = f"{float(values[col_idx['Source_AMag_T1']]):.3f}"
                    
                    # MERR: Target magnitude error (3 decimal places)
                    merr = f"{float(values[col_idx[merr_col]]):.3f}"
                    
                    # FILT: Filter used
                    filt = filter_used
                    
                    # TRANS: Transformation applied
                    trans = trans_flag
                    
                    # MTYPE: Magnitude type (STD = standard, DIF = differential)
                    mtype = "STD"
                    
                    # CNAME: Comparison star name or ENSEMBLE
                    if use_ensemble:
                        cname = "ENSEMBLE"
                        cmag = "na"
                    else:
                        cname = comp_label
                        # Instrumental magnitude of comp star
                        comp_sky = float(values[col_idx[comp_star_cols[0]]])
                        exptime = float(values[col_idx['EXPTIME']])
                        cmag_value = -2.5 * np.log10(comp_sky / exptime)
                        cmag = f"{cmag_value:.3f}"
                    
                    # KNAME: Check star AAVSO label (column 10)
                    kname = check_star_label if check_star_label else "NA"
                    
                    # KMAG: Check star magnitude
                    if use_transformed:
                        # Use transformed standard magnitude
                        try:
                            kmag = f"{float(values[col_idx['V_std_T2']]):.3f}"
                        except (ValueError, KeyError):
                            # Fallback to instrumental
                            if use_ensemble:
                                kmag = f"{float(values[col_idx[check_star_amag_col]]):.3f}"
                            else:
                                check_sky = float(values[col_idx[check_star_sky_col]])
                                exptime = float(values[col_idx['EXPTIME']])
                                kmag_value = -2.5 * np.log10(check_sky / exptime)
                                kmag = f"{kmag_value:.3f}"
                    elif use_ensemble:
                        # Use instrumental apparent magnitude
                        kmag = f"{float(values[col_idx[check_star_amag_col]]):.3f}"
                    else:
                        # Use instrumental magnitude from counts
                        check_sky = float(values[col_idx[check_star_sky_col]])
                        exptime = float(values[col_idx['EXPTIME']])
                        kmag_value = -2.5 * np.log10(check_sky / exptime)
                        kmag = f"{kmag_value:.3f}"
                    
                    # AMASS: Airmass
                    amass = f"{float(values[col_idx['AIRMASS']]):.6f}"
                    
                    # GROUP: Grouping identifier (use 1 for all)
                    group = "1"
                    
                    # CHART: VSP chart identifier (column 14 - redundant with KNAME but kept for spec)
                    chart = chart_id if chart_id else "NA"
                    
                    # NOTES: Extended information
                    try:
                        check_amag = f"{float(values[col_idx[check_star_amag_col]]):.3f}"
                        check_sky = float(values[col_idx[check_star_sky_col]])
                        exptime = float(values[col_idx['EXPTIME']])
                        
                        # Calculate instrumental magnitudes, handling invalid values
                        if check_sky > 0 and exptime > 0:
                            check_ins_mag = -2.5 * np.log10(check_sky / exptime)
                        else:
                            check_ins_mag = float('nan')
                        
                        target_sky = float(values[col_idx['Source-Sky_T1']])
                        if target_sky > 0 and exptime > 0:
                            target_ins_mag = -2.5 * np.log10(target_sky / exptime)
                        else:
                            target_ins_mag = float('nan')
                        
                        notes_parts = [
                            notes,
                            f"KMAG={check_amag}",
                            f"KMAGINS={check_ins_mag:.3f}" if not np.isnan(check_ins_mag) else "KMAGINS=NA",
                            f"KREFMAG={check_star_cat_mag}",
                            f"KREFERR={check_star_cat_mag_err}",
                            f"VMAGINS={target_ins_mag:.3f}" if not np.isnan(target_ins_mag) else "VMAGINS=NA"
                        ]
                    except (ValueError, KeyError, ZeroDivisionError) as e:
                        # If we can't calculate instrumental mags, provide minimal notes
                        notes_parts = [
                            notes,
                            f"KREFMAG={check_star_cat_mag}",
                            f"KREFERR={check_star_cat_mag_err}"
                        ]
                    
                    # If single comp star, add CMAGINS
                    if not use_ensemble:
                        notes_parts.append(f"CMAGINS={cmag}")
                    
                    notes_str = "|".join([n for n in notes_parts if n])
                    
                    # Construct data row
                    # Column 1: AAVSO UID (star_identifier), Column 10: Chart ID (kname)
                    data_row = f"{star_identifier},{date_value},{mag},{merr},{filt},{trans},{mtype},{cname},{cmag},{kname},{kmag},{amass},{group},{chart},{notes_str}"
                    f.write(data_row + "\n")
                    n_rows += 1
            
            print(f"    ✓ AAVSO report created: {output_file}")
            print(f"    {n_rows} observations written")
            
            return output_file
            
        except Exception as e:
            print(f"    ✗ Error creating AAVSO report: {e}")
            import traceback
            traceback.print_exc()
            return None
    
    def transform_to_standard_magnitudes(self, photometry_table_file, vsp_matches, color_basis='auto'):
        """
        Transform instrumental magnitudes to standard V magnitudes using comparison stars.
        
        Uses the transformation equation:
        V_standard = V_instrumental + ZP + k * color
        
        Where:
        - ZP is the zero point (offset)
        - k is the color coefficient (slope)
        - color is the color index (B-V, V-I, or V-R)
        
        Args:
            photometry_table_file: Path to .tbl photometry file
            vsp_matches: Dict mapping star labels (T2, C3, C4...) to VSP star data
                        Each entry should have 'bands' with magnitudes
            color_basis: Color index to use ('bv', 'vi', 'vr', or 'auto').
                         'auto' (default) picks whichever index has the most
                         coverage across the available comparison stars, with
                         preference order vi > bv > vr when coverage is equal.
            
        Returns:
            Dict with transformation results or None on error
        """
        try:
            import statistics

            # ----------------------------------------------------------------
            # Auto-select color basis from available VSP photometry
            # ----------------------------------------------------------------
            if color_basis == 'auto':
                coverage = {'vi': 0, 'bv': 0, 'vr': 0}
                for label, aavso_data in vsp_matches.items():
                    if label == 'T1':
                        continue
                    bands = aavso_data.get('bands', {})
                    v = bands.get('V')
                    if v is None:
                        continue
                    if bands.get('Ic') or bands.get('I'):
                        coverage['vi'] += 1
                    if bands.get('B'):
                        coverage['bv'] += 1
                    if bands.get('R'):
                        coverage['vr'] += 1
                # Preference order when tied: vi > bv > vr
                color_basis = max(['vi', 'bv', 'vr'], key=lambda c: coverage[c])
                print(f"\n    Auto-selected color basis: {color_basis.upper()}  "
                      f"(coverage: V-I={coverage['vi']}, B-V={coverage['bv']}, V-R={coverage['vr']} stars)")
            # ----------------------------------------------------------------

            print(f"\n    Computing photometric transformation...")
            print(f"    Color basis: {color_basis.upper()}")
            
            # Read photometry table
            with open(photometry_table_file, 'r') as f:
                lines = f.readlines()
            
            if len(lines) < 2:
                print(f"    ✗ Empty or invalid photometry table")
                return None
            
            # Parse header and rows
            header = lines[0].strip().split('\t')
            col_idx = {col: i for i, col in enumerate(header)}
            
            rows = []
            for line in lines[1:]:
                if line.strip():
                    values = line.strip().split('\t')
                    row = {header[i]: values[i] for i in range(len(values))}
                    rows.append(row)
            
            # Collect transformation data points from matched comparison stars
            data_points = []
            
            for row_idx, row in enumerate(rows):
                for label, aavso_data in vsp_matches.items():
                    # Skip T1 (variable) - we'll apply transformation to it later
                    if label == 'T1':
                        continue
                    
                    # Get instrumental magnitude column
                    inst_mag_col = f"Source_AMag_{label}"
                    if inst_mag_col not in col_idx:
                        continue
                    
                    try:
                        inst_mag = float(row[inst_mag_col])
                    except (ValueError, TypeError, KeyError):
                        continue
                    
                    # Get standard magnitudes from VSP data
                    bands = aavso_data.get('bands', {})
                    std_v_mag = bands.get('V')
                    std_b_mag = bands.get('B')
                    std_i_mag = bands.get('Ic') or bands.get('I')
                    std_r_mag = bands.get('R')
                    
                    if std_v_mag is None:
                        continue
                    
                    # Calculate color index based on color_basis
                    color_index = None
                    if color_basis == 'bv' and std_b_mag is not None:
                        color_index = std_b_mag - std_v_mag
                    elif color_basis == 'vi' and std_i_mag is not None:
                        color_index = std_v_mag - std_i_mag
                    elif color_basis == 'vr' and std_r_mag is not None:
                        color_index = std_v_mag - std_r_mag
                    
                    if color_index is not None:
                        # Delta mag = standard - instrumental
                        delta_mag = std_v_mag - inst_mag
                        data_points.append({
                            'label': label,
                            'inst_mag': inst_mag,
                            'std_mag': std_v_mag,
                            'color': color_index,
                            'delta': delta_mag,
                            'row_idx': row_idx
                        })
            
            if len(data_points) < 2:
                print(f"    ✗ Insufficient data points for transformation ({len(data_points)} found, need ≥2)")
                return None
            
            print(f"    Collected {len(data_points)} data points from comparison stars")
            
            # Calculate per-frame zero points for sigma clipping
            frame_zps = []
            for row_idx, row in enumerate(rows):
                frame_data = []
                for label, aavso_data in vsp_matches.items():
                    if label == 'T1':
                        continue
                    
                    inst_mag_col = f"Source_AMag_{label}"
                    if inst_mag_col not in col_idx:
                        continue
                    
                    try:
                        inst_mag = float(row[inst_mag_col])
                    except (ValueError, TypeError, KeyError):
                        continue
                    
                    bands = aavso_data.get('bands', {})
                    std_v_mag = bands.get('V')
                    std_i_mag = bands.get('Ic') or bands.get('I')
                    std_b_mag = bands.get('B')
                    std_r_mag = bands.get('R')

                    if std_v_mag is None:
                        continue

                    if color_basis == 'vi' and std_i_mag is not None:
                        color_index = std_v_mag - std_i_mag
                    elif color_basis == 'bv' and std_b_mag is not None:
                        color_index = std_b_mag - std_v_mag
                    elif color_basis == 'vr' and std_r_mag is not None:
                        color_index = std_v_mag - std_r_mag
                    else:
                        continue
                    
                    delta_mag = std_v_mag - inst_mag
                    frame_data.append({
                        'color': color_index,
                        'delta': delta_mag
                    })
                
                if len(frame_data) >= 2:
                    # Calculate ZP and k for this frame
                    n = len(frame_data)
                    sum_color = sum(p['color'] for p in frame_data)
                    sum_delta = sum(p['delta'] for p in frame_data)
                    sum_color_sq = sum(p['color']**2 for p in frame_data)
                    sum_color_delta = sum(p['color'] * p['delta'] for p in frame_data)
                    
                    denom = n * sum_color_sq - sum_color**2
                    if abs(denom) < 1e-10:
                        zp = sum_delta / n
                        k = 0.0
                    else:
                        k = (n * sum_color_delta - sum_color * sum_delta) / denom
                        zp = (sum_delta - k * sum_color) / n
                    
                    # Calculate RMS for this frame
                    residuals = []
                    for p in frame_data:
                        predicted = zp + k * p['color']
                        residuals.append(p['delta'] - predicted)
                    rms = np.sqrt(sum(r**2 for r in residuals) / len(residuals))
                    
                    frame_zps.append({
                        'row_idx': row_idx,
                        'label': row.get('Label', ''),
                        'hjd': row.get('HJD_UTC', ''),
                        'n_stars': n,
                        'zp': zp,
                        'k': k,
                        'rms': rms
                    })
            
            # Iterative 3-sigma clipping on ZP and k until convergence
            if len(frame_zps) > 0:
                current_frames = frame_zps.copy()
                all_rejected = []
                round_num = 0
                
                while True:
                    round_num += 1
                    zps_list = [f['zp'] for f in current_frames]
                    ks_list = [f['k'] for f in current_frames]
                    
                    mean_zp = np.mean(zps_list)
                    std_zp = np.std(zps_list)
                    mean_k = np.mean(ks_list)
                    std_k = np.std(ks_list)
                    
                    # Apply 3-sigma clip
                    next_frames = []
                    round_rejected = []
                    
                    for f in current_frames:
                        if (abs(f['zp'] - mean_zp) <= 3 * std_zp and 
                            abs(f['k'] - mean_k) <= 3 * std_k):
                            next_frames.append(f)
                        else:
                            round_rejected.append(f)
                    
                    if len(round_rejected) == 0:
                        # Converged - no more outliers
                        print(f"    Iterative 3-sigma clipping converged after {round_num} rounds")
                        print(f"      Final: {len(next_frames)}/{len(frame_zps)} frames retained")
                        good_frames = next_frames
                        rejected_frames = all_rejected
                        break
                    else:
                        print(f"    Round {round_num}: {len(next_frames)}/{len(current_frames)} frames retained, {len(round_rejected)} rejected")
                        all_rejected.extend(round_rejected)
                        current_frames = next_frames
                        
                        # Safety check to prevent infinite loop
                        if round_num > 10 or len(next_frames) < 10:
                            print(f"    Warning: Stopped after {round_num} rounds")
                            good_frames = next_frames
                            rejected_frames = all_rejected
                            break
                
                if round_num == 1:
                    # Store initial stats for first round
                    initial_zps = [f['zp'] for f in frame_zps]
                    initial_ks = [f['k'] for f in frame_zps]
                    mean_zp = np.mean(initial_zps)
                    std_zp = np.std(initial_zps)
                    mean_k = np.mean(initial_ks)
                    std_k = np.std(initial_ks)
                    zps_list = initial_zps
                    ks_list = initial_ks
                
                print(f"    Total rejected: {len(rejected_frames)} frames")
                
                # Write ZP log file
                log_file = Path(str(photometry_table_file).replace('.tbl', '_zp.log'))
                with open(log_file, 'w') as f:
                    f.write("# Zero Point Analysis Log\n")
                    f.write(f"# Photometry file: {Path(photometry_table_file).name}\n")
                    f.write(f"# Color basis: {color_basis.upper()}\n")
                    f.write(f"# Sigma clipping: Iterative 3-sigma (converged in {round_num} rounds)\n")
                    f.write(f"# Total frames: {len(frame_zps)}\n")
                    f.write(f"# Good frames (after clipping): {len(good_frames)}\n")
                    f.write(f"# Rejected frames: {len(rejected_frames)}\n")
                    f.write("#\n")
                    f.write(f"# Statistics BEFORE clipping:\n")
                    f.write(f"#   ZP:  mean={mean_zp:.3f}, std={std_zp:.3f}, range={min(zps_list):.3f} to {max(zps_list):.3f}\n")
                    f.write(f"#   k:   mean={mean_k:.3f}, std={std_k:.3f}\n")
                    
                    if good_frames:
                        good_zps = [f['zp'] for f in good_frames]
                        good_ks = [f['k'] for f in good_frames]
                        good_rms = [f['rms'] for f in good_frames]
                        f.write(f"#\n")
                        f.write(f"# Statistics AFTER iterative 3-sigma clipping:\n")
                        f.write(f"#   ZP:  mean={np.mean(good_zps):.3f}, std={np.std(good_zps):.3f}, range={min(good_zps):.3f} to {max(good_zps):.3f}\n")
                        f.write(f"#   k:   mean={np.mean(good_ks):.3f}, std={np.std(good_ks):.3f}\n")
                        f.write(f"#   RMS: mean={np.mean(good_rms):.3f}, median={np.median(good_rms):.3f}\n")
                    
                    f.write("#\n")
                    f.write(f"{'Frame':<50} {'N_stars':>7} {'ZP':>8} {'k':>8} {'RMS':>8} {'HJD':>15} {'Status':>10}\n")
                    f.write("-" * 120 + "\n")
                    
                    for fdata in frame_zps:
                        status = "GOOD" if fdata in good_frames else "REJECTED"
                        f.write(f"{fdata['label']:<50} {fdata['n_stars']:>7} {fdata['zp']:>8.3f} "
                               f"{fdata['k']:>8.3f} {fdata['rms']:>8.3f} {fdata['hjd']:>15} {status:>10}\n")
                
                print(f"    ✓ ZP log written: {log_file.name}")
                
                # Use clipped data for final transformation
                if good_frames:
                    # Recalculate using only good frames
                    good_data_points = []
                    good_row_indices = set(f['row_idx'] for f in good_frames)
                    
                    for p in data_points:
                        if p['row_idx'] in good_row_indices:
                            good_data_points.append(p)
                    
                    if len(good_data_points) >= 2:
                        data_points = good_data_points
                        print(f"    Using {len(data_points)} data points from clipped frames")
            
            # Fit linear transformation: delta_mag = ZP + k * color
            # Using least squares fit on clipped data
            n = len(data_points)
            sum_color = sum(p['color'] for p in data_points)
            sum_delta = sum(p['delta'] for p in data_points)
            sum_color_sq = sum(p['color']**2 for p in data_points)
            sum_color_delta = sum(p['color'] * p['delta'] for p in data_points)
            
            # Solve for slope (k) and intercept (ZP)
            denom = n * sum_color_sq - sum_color**2
            if abs(denom) < 1e-10:
                # All colors are the same, just compute mean zero point
                zero_point = sum_delta / n
                color_coeff = 0.0
            else:
                color_coeff = (n * sum_color_delta - sum_color * sum_delta) / denom
                zero_point = (sum_delta - color_coeff * sum_color) / n
            
            # Calculate RMS residual
            residuals = []
            for p in data_points:
                predicted = zero_point + color_coeff * p['color']
                residuals.append(p['delta'] - predicted)
            
            rms = np.sqrt(sum(r**2 for r in residuals) / len(residuals)) if residuals else float('nan')
            
            # Count unique stars
            unique_stars = len(set(p['label'] for p in data_points))
            
            print(f"    ✓ Transformation computed (after clipping):")
            print(f"      Zero point: {zero_point:.3f}")
            print(f"      Color coefficient (k): {color_coeff:.3f}")
            print(f"      RMS residual: {rms:.3f} mag")
            print(f"      Stars used: {unique_stars}")
            
            # Compute median color from comparison stars — used for T1 (unknown true color)
            comp_colors = [p['color'] for p in data_points]
            median_color = statistics.median(comp_colors) if comp_colors else 0.0

            print(f"      Median comparison color: {median_color:.3f}")

            # ----------------------------------------------------------------
            # Look up T2's own catalog color so we can transform it correctly.
            # For T1 (variable) we have no known color, so we fall back to
            # median_color as a proxy.  Using T2's true color avoids a spurious
            # constant offset in V_std_T2.
            # ----------------------------------------------------------------
            t2_color = median_color  # safe default
            t2_bands = vsp_matches.get('T2', {}).get('bands', {})
            t2_v = t2_bands.get('V')
            if t2_v is not None:
                if color_basis == 'vi':
                    t2_i = t2_bands.get('Ic') or t2_bands.get('I')
                    if t2_i is not None:
                        t2_color = float(t2_v) - float(t2_i)
                elif color_basis == 'bv':
                    t2_b = t2_bands.get('B')
                    if t2_b is not None:
                        t2_color = float(t2_b) - float(t2_v)
                elif color_basis == 'vr':
                    t2_r = t2_bands.get('R')
                    if t2_r is not None:
                        t2_color = float(t2_v) - float(t2_r)
            print(f"      T2 catalog color ({color_basis.upper()}): {t2_color:.3f}")

            # ----------------------------------------------------------------
            # Build a fast lookup: good data points grouped by frame index.
            # This is used to compute a per-frame ZP below.
            # ----------------------------------------------------------------
            points_by_frame = {}
            for p in data_points:
                points_by_frame.setdefault(p['row_idx'], []).append(p)

            # ----------------------------------------------------------------
            # Apply transformation to T1 and T2 using PER-FRAME zero point.
            #
            # The global color coefficient k is an instrument/filter property
            # that is stable throughout the night.  The zero point, however,
            # tracks atmospheric transparency and can drift by tenths of a
            # magnitude during a session.  Applying a single nightly ZP to
            # each frame independently smuggles that drift into V_std_T2,
            # producing spurious variability that mimics the transparency
            # pattern (and therefore often resembles the variable star's curve).
            #
            # Instead we compute, for each frame separately:
            #   ZP_frame = mean(std_V_ci - inst_mag_ci - k * color_ci)
            # over all good comp stars in that frame.  This absorbs per-frame
            # transparency changes the same way they affect every star, leaving
            # V_std_T2 flat (as it should be for a non-variable star).
            # ----------------------------------------------------------------
            transformed_mags = {'T1': [], 'T2': []}
            zp_frame_values = []   # for diagnostics

            for row_idx, row in enumerate(rows):
                # Per-frame zero point from good comp stars in this frame
                frame_pts = points_by_frame.get(row_idx, [])
                if frame_pts:
                    zp_residuals = [p['delta'] - color_coeff * p['color'] for p in frame_pts]
                    zp_frame = statistics.mean(zp_residuals)
                    n_comp_frame = len(frame_pts)
                    # ZP uncertainty = std of residuals / sqrt(N)  (standard error of the mean)
                    # Use population std; fall back to global rms when only 1 comp star
                    if n_comp_frame >= 2:
                        zp_frame_err = statistics.pstdev(zp_residuals) / np.sqrt(n_comp_frame)
                    else:
                        zp_frame_err = rms / np.sqrt(max(n_comp_frame, 1))
                else:
                    zp_frame = zero_point  # fallback if all comps rejected for this frame
                    zp_frame_err = rms      # conservative
                zp_frame_values.append(zp_frame)

                # Transform T1 (variable — use median comp color as proxy)
                try:
                    t1_inst = float(row['Source_AMag_T1'])
                    t1_inst_err = float(row.get('Source_AMag_Err_T1', 0.0))
                    t1_std = t1_inst + zp_frame + color_coeff * median_color
                    # σ²(V_std) = σ²(inst) + σ²(ZP_frame)
                    # Color-term error omitted: T1 color is unknown so no further
                    # propagation is possible; ZP already absorbs most of that.
                    t1_std_err = np.sqrt(t1_inst_err**2 + zp_frame_err**2)
                    transformed_mags['T1'].append({
                        'row': row_idx,
                        'inst_mag': t1_inst,
                        'std_mag': t1_std,
                        'std_err': t1_std_err,
                        'zp_frame': zp_frame,
                        'color_used': median_color
                    })
                except (KeyError, ValueError, TypeError):
                    pass

                # Transform T2 (check star — use its own catalog color)
                try:
                    t2_inst = float(row['Source_AMag_T2'])
                    t2_inst_err = float(row.get('Source_AMag_Err_T2', 0.0))
                    t2_std = t2_inst + zp_frame + color_coeff * t2_color
                    # σ²(V_std) = σ²(inst) + σ²(ZP_frame)
                    # T2 has a known color so the color term is exact — no extra term.
                    t2_std_err = np.sqrt(t2_inst_err**2 + zp_frame_err**2)
                    transformed_mags['T2'].append({
                        'row': row_idx,
                        'inst_mag': t2_inst,
                        'std_mag': t2_std,
                        'std_err': t2_std_err,
                        'zp_frame': zp_frame,
                        'color_used': t2_color
                    })
                except (KeyError, ValueError, TypeError):
                    pass

            if zp_frame_values:
                zp_arr = np.array(zp_frame_values)
                print(f"      Per-frame ZP: mean={np.mean(zp_arr):.3f}, "
                      f"σ={np.std(zp_arr):.3f}, "
                      f"range=[{np.min(zp_arr):.3f}, {np.max(zp_arr):.3f}]")
                if np.std(zp_arr) > 0.05:
                    print(f"      ⚠ ZP σ > 0.05 mag — per-frame correction is important for these data")
            
            print(f"    ✓ Transformed {len(transformed_mags['T1'])} T1 measurements")
            print(f"    ✓ Transformed {len(transformed_mags['T2'])} T2 measurements")
            
            # Write transformed photometry table
            output_file = Path(str(photometry_table_file).replace('.tbl', '_transformed.tbl'))
            
            if self.dry_run:
                print(f"    [DRY RUN] Would write transformed photometry table to: {output_file}")
                return True
            
            with open(output_file, 'w') as f:
                # Write header with additional columns
                new_header = header + ['V_std_T1', 'V_std_Err_T1', 'V_std_T2', 'V_std_Err_T2']
                f.write('\t'.join(new_header) + '\n')

                # Build index: row_idx -> entry  (avoids O(N²) search)
                t1_by_row = {e['row']: e for e in transformed_mags['T1']}
                t2_by_row = {e['row']: e for e in transformed_mags['T2']}

                # Write rows with transformed magnitudes
                for row_idx, row in enumerate(rows):
                    t1_entry = t1_by_row.get(row_idx)
                    t2_entry = t2_by_row.get(row_idx)

                    t1_std     = t1_entry['std_mag'] if t1_entry else None
                    t1_std_err = t1_entry['std_err'] if t1_entry else None
                    t2_std     = t2_entry['std_mag'] if t2_entry else None
                    t2_std_err = t2_entry['std_err'] if t2_entry else None

                    # Write original row values
                    row_values = [row.get(col, '') for col in header]

                    # Append the four new columns
                    row_values.append(f'{t1_std:.6f}'     if t1_std     is not None else '')
                    row_values.append(f'{t1_std_err:.6f}' if t1_std_err is not None else '')
                    row_values.append(f'{t2_std:.6f}'     if t2_std     is not None else '')
                    row_values.append(f'{t2_std_err:.6f}' if t2_std_err is not None else '')

                    f.write('\t'.join(row_values) + '\n')
            
            print(f"    ✓ Transformed table written: {output_file}")
            
            return {
                'zero_point': zero_point,
                'color_coefficient': color_coeff,
                'rms': rms,
                'num_stars': unique_stars,
                'num_obs': len(data_points),
                'median_color': median_color,
                'transformed_mags': transformed_mags,
                'output_file': str(output_file),
                'success': True
            }
            
        except Exception as e:
            print(f"    ✗ Error in transformation: {e}")
            import traceback
            traceback.print_exc()
            return None
    
    def update_target_status(self, date, target_name, filter_name, apphot_status):
        """
        Update the apphot status for a target in the database.
        
        Args:
            date: Observation date (YYYYMMDD format)
            target_name: Name of the target
            filter_name: Filter used
            apphot_status: Status to set ('validate', 'nocomps', 'novsp', etc.)
        """
        if self.dry_run:
            print(f"    [DRY RUN] Would update target status: apphot='{apphot_status}' for {date}/{target_name}/{filter_name}")
            return True
        
        try:
            cursor = self.conn.cursor()
            cursor.execute('''
                UPDATE target SET apphot = ?
                WHERE date = ? AND target_name = ? AND filter = ?
            ''', (apphot_status, date, target_name, filter_name))
            
            self.conn.commit()
            rows_updated = cursor.rowcount
            
            if rows_updated > 0:
                print(f"    ✓ Updated target status: apphot='{apphot_status}'")
                return True
            else:
                print(f"    ✗ No target found for {date}/{target_name}/{filter_name}")
                return False
                
        except Exception as e:
            print(f"    ✗ Error updating target status: {e}")
            return False
    
    def process_phase6_transformation(self, date, target_name, filter_name, photometry_table_file, vsp_matches, color_basis='vi'):
        """
        Complete Phase 6 workflow: transform magnitudes and update database status.
        
        Args:
            date: Observation date (YYYYMMDD format)
            target_name: Name of the target
            filter_name: Filter used
            photometry_table_file: Path to .tbl photometry file
            vsp_matches: Dict mapping star labels to VSP star data
            color_basis: Color index to use ('bv', 'vi', 'vr')
            
        Returns:
            True if successful and status updated to 'validate', False otherwise
        """
        try:
            print(f"\n{'='*60}")
            print(f"Phase 6: Photometric Transformation")
            print(f"Target: {date}/{target_name}/{filter_name}")
            print(f"{'='*60}")
            
            # Perform transformation
            result = self.transform_to_standard_magnitudes(
                photometry_table_file=photometry_table_file,
                vsp_matches=vsp_matches,
                color_basis=color_basis
            )
            
            if result and result.get('success'):
                # Check transformation quality
                rms = result.get('rms', float('inf'))
                num_stars = result.get('num_stars', 0)
                
                # Quality thresholds (adjust as needed)
                rms_threshold = 0.5  # magnitudes
                min_stars = 2
                
                if rms > rms_threshold:
                    print(f"    ⚠ Warning: RMS residual ({rms:.3f}) exceeds threshold ({rms_threshold})")
                    apphot_status = 'high_rms'
                elif num_stars < min_stars:
                    print(f"    ⚠ Warning: Too few stars ({num_stars}) for transformation")
                    apphot_status = 'few_stars'
                else:
                    print(f"    ✓ Transformation quality acceptable")
                    apphot_status = 'validate'
                
                # Update database
                success = self.update_target_status(date, target_name, filter_name, apphot_status)
                
                if success and apphot_status == 'validate':
                    print(f"\n{'='*60}")
                    print(f"✓ Phase 6 Complete: Status set to 'validate'")
                    print(f"{'='*60}")
                    return True
                else:
                    print(f"\n{'='*60}")
                    print(f"⚠ Phase 6 Complete: Status set to '{apphot_status}'")
                    print(f"{'='*60}")
                    return False
            else:
                # Transformation failed
                print(f"    ✗ Transformation failed")
                self.update_target_status(date, target_name, filter_name, 'trans_failed')
                return False
                
        except Exception as e:
            print(f"    ✗ Error in Phase 6 processing: {e}")
            import traceback
            traceback.print_exc()
            self.update_target_status(date, target_name, filter_name, 'trans_error')
            return False
    
    def _write_photometry_table(self, output_file, rows, stars):
        """Write photometry table in tab-separated format."""
        if self.dry_run:
            print(f"    [DRY RUN] Would write photometry table to: {output_file}")
            return
        
        # Build column headers
        base_cols = ['Label', 'slice', 'Saturated', 'J.D.-2400000', 'JD_UTC', 'JD_SOBS', 
                     'HJD_UTC', 'BJD_TDB', 'AIRMASS', 'ALT_OBJ', 'CCD-TEMP', 'EXPTIME', 
                     'EXPOSURE', 'RAOBJ2K', 'DECOBJ2K', 'FWHM_Mean', 'Source_Radius', 
                     'Sky_Rad(min)', 'Sky_Rad(max)']
        
        # Relative flux columns for all stars
        rel_flux_cols = []
        for star in stars:
            label = star['label']
            rel_flux_cols.extend([f'rel_flux_{label}'])
        for star in stars:
            label = star['label']
            rel_flux_cols.extend([f'rel_flux_err_{label}'])
        for star in stars:
            label = star['label']
            rel_flux_cols.extend([f'rel_flux_SNR_{label}'])
        
        # Total comparison star flux
        comp_flux_cols = ['tot_C_cnts', 'tot_C_err']
        
        # Per-star detailed columns
        star_cols = []
        for star in stars:
            label = star['label']
            star_cols.extend([
                f'X(IJ)_{label}', f'Y(IJ)_{label}', f'X(FITS)_{label}', f'Y(FITS)_{label}',
                f'RA_{label}', f'DEC_{label}', f'Source-Sky_{label}', f'Source_Error_{label}',
                f'Source_AMag_{label}', f'Source_AMag_Err_{label}', f'Source_SNR_{label}',
                f'Peak_{label}', f'Mean_{label}', f'Sky/Pixel_{label}', f'FWHM_{label}',
                f'Width_{label}', f'X-Width_{label}', f'Y-Width_{label}', f'Angle_{label}',
                f'Roundness_{label}'
            ])
        
        # N_Src_Pixels and N_Sky_Pixels columns (only for T2 onwards per AIJ format)
        n_pix_cols = []
        for star in stars[1:]:  # Skip T1
            label = star['label']
            n_pix_cols.extend([f'N_Src_Pixels_{label}', f'N_Sky_Pixels_{label}'])
        
        all_cols = base_cols + rel_flux_cols + comp_flux_cols + star_cols + n_pix_cols
        
        # Write to file
        with open(output_file, 'w') as f:
            # Write header
            f.write('\t'.join(all_cols) + '\n')
            
            # Write data rows
            for row in rows:
                values = []
                for col in all_cols:
                    val = row.get(col, '')
                    if isinstance(val, float):
                        if 'JD' in col or 'AIRMASS' in col or 'ALT' in col:
                            values.append(f'{val:.10f}')
                        elif 'flux' in col or 'Source' in col or 'Sky' in col or 'Peak' in col:
                            values.append(f'{val:.10f}')
                        elif 'Mag' in col:
                            values.append(f'{val:.6f}')
                        elif 'SNR' in col:
                            values.append(f'{val:.10f}')
                        elif 'Width' in col or 'FWHM' in col:
                            values.append(f'{val:.10f}')
                        elif 'X(' in col or 'Y(' in col or 'RA_' in col or 'DEC_' in col:
                            values.append(f'{val:.10f}')
                        else:
                            values.append(f'{val:.10f}')
                    elif isinstance(val, int):
                        values.append(str(val))
                    else:
                        values.append(str(val))
                f.write('\t'.join(values) + '\n')
    
    @staticmethod
    def _select_reference_star(suitable_stars, image_shape):
        """Choose a suitable PSF star using normalized distance from image center."""
        image_height, image_width = image_shape
        center_x = (image_width - 1) / 2.0
        center_y = (image_height - 1) / 2.0

        well_focused = [star for star in suitable_stars if 0.3 <= star['sharpness'] <= 0.7]
        candidates = well_focused or suitable_stars

        def center_loss(star):
            x_offset = (star['x'] - center_x) / max(center_x, 1.0)
            y_offset = (star['y'] - center_y) / max(center_y, 1.0)
            return np.hypot(x_offset, y_offset), -star['peak']

        return min(candidates, key=center_loss)

    @staticmethod
    def _filter_stars_by_peak_range(stars, min_counts, max_counts):
        """Select stars from the first populated peak-count range."""
        peak_ranges = [(min_counts, max_counts), (2000, 5000), (1000, 2000)]
        for lower, upper in peak_ranges:
            matching = [star for star in stars if lower <= star['peak'] <= upper]
            if matching:
                return matching, (lower, upper)
        return [], None

    def fit_psf_and_determine_aperture(self, fits_file, min_counts=5000, max_counts=30000, force_fwhm=None):
        """
        Find a suitable reference star and measure FWHM using radial profile (AIJ-style).
        
        Args:
            fits_file: Path to FITS file
            min_counts: Minimum peak counts for reference star
            max_counts: Maximum peak counts for reference star
            force_fwhm: If provided, use this FWHM value instead of measuring
            
        Returns:
            Dictionary with aperture parameters or None if measurement fails
        """
        try:
            if force_fwhm:
                print(f"    Using specified FWHM={force_fwhm:.2f} pixels")
                fwhm = force_fwhm
            else:
                print(f"    Determining aperture from seeing profile...")
                print(f"    Seeing reference image: {Path(fits_file).name}")
            
            with fits.open(fits_file) as hdul:
                data = hdul[0].data.astype(float)
                
                # Estimate background
                bkg_estimator = MMMBackground()
                bkg = bkg_estimator(data)
                
                # Find stars in the image
                std_estimator = MADStdBackgroundRMS()
                std = std_estimator(data)
                
                daofind = DAOStarFinder(fwhm=4.0, threshold=5.0 * std)
                sources = daofind(data - bkg)
                
                if sources is None or len(sources) == 0:
                    print(f"    ✗ No stars detected in image")
                    return None
                
                # Collect detected stars, then try progressively fainter peak ranges.
                candidate_stars = []
                for src in sources:
                    x, y = int(src['xcentroid']), int(src['ycentroid'])
                    
                    # Check if within image bounds
                    if x < 50 or x >= data.shape[1] - 50 or y < 50 or y >= data.shape[0] - 50:
                        continue
                    
                    # Get peak value in 5x5 region around centroid
                    cutout = data[y-2:y+3, x-2:x+3]
                    peak = np.max(cutout) - bkg
                    
                    candidate_stars.append({
                            'x': x,
                            'y': y,
                            'peak': peak,
                            'flux': src['flux'],
                            'sharpness': src['sharpness']
                    })

                suitable_stars, selected_peak_range = self._filter_stars_by_peak_range(
                    candidate_stars, min_counts, max_counts
                )
                
                if not suitable_stars:
                    print(f"    ✗ No stars found with peak counts {min_counts}-{max_counts}, "
                          "2000-5000, or 1000-2000")
                    return None

                selected_min, selected_max = selected_peak_range
                if selected_peak_range != (min_counts, max_counts):
                    print(f"    No stars found with peak counts {min_counts}-{max_counts}; "
                          f"trying {selected_min}-{selected_max}")
                
                ref_star = self._select_reference_star(suitable_stars, data.shape)
                center_x = (data.shape[1] - 1) / 2.0
                center_y = (data.shape[0] - 1) / 2.0
                center_distance = np.hypot(ref_star['x'] - center_x, ref_star['y'] - center_y)

                print(f"    Reference star: ({ref_star['x']}, {ref_star['y']}), "
                      f"peak={ref_star['peak']:.0f} counts, sharpness={ref_star['sharpness']:.3f}, "
                      f"distance from center={center_distance:.0f} px")
                
                # Extract cutout around star
                size = 40
                x, y = ref_star['x'], ref_star['y']
                cutout = data[y-size:y+size+1, x-size:x+size+1].copy()
                cutout -= bkg
                
                # AIJ Seeing Profile method: Compute radial profile
                # Create radial distance array from center
                cy, cx = size, size  # Center of cutout
                y_idx, x_idx = np.ogrid[0:cutout.shape[0], 0:cutout.shape[1]]
                
                # Refine centroid: find actual peak within central region
                central = cutout[cy-2:cy+3, cx-2:cx+3]
                peak_offset = np.unravel_index(np.argmax(central), central.shape)
                cy_refined = cy + (peak_offset[0] - 2)
                cx_refined = cx + (peak_offset[1] - 2)
                
                # Recompute radii from refined center
                r = np.sqrt((x_idx - cx_refined)**2 + (y_idx - cy_refined)**2)
                
                # Compute radial bins (AIJ uses integer bins)
                max_radius = min(size, 30)
                radii_sum = np.zeros(max_radius)
                means_sum = np.zeros(max_radius)
                counts = np.zeros(max_radius, dtype=int)
                
                # Accumulate values in bins
                for j in range(cutout.shape[0]):
                    for i in range(cutout.shape[1]):
                        radius = r[j, i]
                        bin_idx = int(radius)
                        if bin_idx < max_radius:
                            radii_sum[bin_idx] += radius
                            means_sum[bin_idx] += cutout[j, i]
                            counts[bin_idx] += 1
                
                # Compute mean values per bin
                radii = np.zeros(max_radius)
                profile = np.zeros(max_radius)
                
                for bin_idx in range(max_radius):
                    if counts[bin_idx] > 0:
                        radii[bin_idx] = radii_sum[bin_idx] / counts[bin_idx]
                        profile[bin_idx] = means_sum[bin_idx] / counts[bin_idx]
                
                # Find mean peak (maximum of binned profile)
                mean_peak = np.max(profile)
                
                # Normalize profile by mean peak (AIJ method)
                profile_normalized = profile / mean_peak
                
                # Find FWHM: radius where normalized profile crosses 0.5
                try:
                    # Find where profile crosses half-max (0.5 after normalization)
                    above_half = profile_normalized > 0.5
                    if np.any(above_half):
                        # Find last index above half-max
                        last_above = np.where(above_half)[0][-1]
                        
                        if last_above < len(radii) - 1:
                            # Linear interpolation between points (AIJ method)
                            r1, r2 = radii[last_above], radii[last_above + 1]
                            v1, v2 = profile_normalized[last_above], profile_normalized[last_above + 1]
                            
                            # Interpolate to 0.5
                            if v1 != v2:
                                r_half = r1 + (0.5 - v1) * (r2 - r1) / (v2 - v1)
                            else:
                                r_half = r1
                            
                            fwhm = 2.0 * r_half
                        else:
                            # Use last point as estimate
                            fwhm = 2.0 * radii[last_above]
                    else:
                        # Peak not well-defined
                        print(f"    ✗ Could not measure FWHM from radial profile")
                        return 'badpsf'
                    
                    print(f"    Seeing profile: FWHM={fwhm:.2f} pixels")
                    
                    # Check if FWHM is reasonable (2-40 pixels)
                    if fwhm < 2.0 or fwhm > 40.0:
                        print(f"    ✗ FWHM outside reasonable range (2-40 pixels)")
                        return 'badpsf'
                    
                    # AIJ aperture determination: find where flux drops below cutoff (default 1%)
                    # This is the PRIMARY method - FWHM fallback only if this fails
                    flux_cutoff = 0.01  # 1% of peak
                    found_r1 = False
                    
                    for bin_idx in range(1, len(profile_normalized)):
                        if profile_normalized[bin_idx] < flux_cutoff:
                            # Found where flux drops below 1%
                            r1 = radii[bin_idx]
                            r2 = r1 * 2.0
                            r3 = r2 * 2.0
                            found_r1 = True
                            break
                    
                    if not found_r1:
                        # Fallback to FWHM-based (AIJ lines 285-288)
                        r1 = fwhm * 1.7
                        r2 = fwhm * 3.4
                        r3 = fwhm * 6.8
                        print(f"    Using FWHM-based radii (fallback)")
                    else:
                        print(f"    Using flux-cutoff based radii (1% point)")
                    
                    # Round radii (AIJ does this)
                    aperture_radius = int(np.ceil(r1))
                    annulus_inner = int(np.ceil(r2))
                    annulus_outer = int(np.ceil(r3))
                    
                    print(f"    ✓ Aperture: r={aperture_radius} px, annulus: {annulus_inner}-{annulus_outer} px")
                    
                    return {
                        'fwhm': fwhm,
                        'aperture_radius': float(aperture_radius),
                        'annulus_inner': float(annulus_inner),
                        'annulus_outer': float(annulus_outer),
                        'ref_star_x': ref_star['x'],
                        'ref_star_y': ref_star['y']
                    }
                    
                except Exception as e:
                    print(f"    ✗ FWHM measurement failed: {e}")
                    return 'badpsf'
                    
        except Exception as e:
            print(f"    ✗ Error in seeing profile analysis: {e}")
            return None
    
    def process_science_targets(self, night_names=None):
        """Process all unprocessed science targets (Phase 3).
        
        Args:
            night_names: List of night directory names to process. If None, process all targets.
        """
        cursor = self.conn.cursor()
        
        # Get all targets that need processing (proc_bias and proc_flat are 0)
        if night_names:
            placeholders = ','.join(['?' for _ in night_names])
            cursor.execute(f'''
                SELECT date, target_name, filter, num_images 
                FROM target 
                WHERE proc_bias = 0 AND proc_flat = 0
                AND date IN ({placeholders})
                ORDER BY date, target_name, filter
            ''', night_names)
        else:
            cursor.execute('''
                SELECT date, target_name, filter, num_images 
                FROM target 
                WHERE proc_bias = 0 AND proc_flat = 0
                ORDER BY date, target_name, filter
            ''')
        
        targets = cursor.fetchall()
        
        if not targets:
            print("\nNo targets need processing")
            return
            
        print(f"\n{'='*60}")
        print(f"PHASE 3: Processing {len(targets)} target(s)")
        print(f"{'='*60}")
        
        for date, target_name, filter_name, num_images in targets:
            print(f"\nProcessing {date}/{target_name} (filter: {filter_name}, {num_images} images)")
            
            # Find calibration files
            bias_date, bias_path = self.find_closest_calibration(date, 'Bias')
            flat_date, flat_path = self.find_closest_calibration(date, 'Flat', filter_name)
            
            if bias_path:
                print(f"  Using bias from {bias_date}: {bias_path}")
            else:
                print(f"  WARNING: No bias calibration found")
                bias_date = 'nocal'
                
            if flat_path:
                print(f"  Using flat from {flat_date}: {flat_path}")
            else:
                print(f"  WARNING: No flat calibration found")
                flat_date = 'nocal'
            
            # Get science files
            # Check if data_dir is already the night directory (avoid double-nesting)
            if self.data_dir.name == date:
                light_dir = self.data_dir / 'Light' / target_name
            else:
                light_dir = self.data_dir / date / 'Light' / target_name
                
            if not light_dir.exists():
                print(f"  ERROR: Light directory not found: {light_dir}")
                continue
                
            # Create Reduced_images directory
            reduced_dir = light_dir / 'Reduced_images'
            if self.dry_run:
                print(f"  [DRY RUN] Would create directory: {reduced_dir}")
            else:
                reduced_dir.mkdir(exist_ok=True)
            
            science_files = sorted(light_dir.glob('*.fits'))
            # Filter by the correct filter
            science_files = [f for f in science_files if self.get_filter_from_fits(f) == filter_name]
            
            processed_count = 0
            for science_file in science_files:
                # Skip if already in Reduced_images
                if 'Reduced_images' in str(science_file):
                    continue
                    
                output_file = reduced_dir / science_file.name

                # Check if already WCS solved successfully — skip entirely
                already_wcs = False
                if not self.dry_run:
                    cursor.execute(
                        'SELECT success FROM wcs WHERE date=? AND target_name=? AND filter=? AND filename=?',
                        (date, target_name, filter_name, science_file.name)
                    )
                    wcs_row = cursor.fetchone()
                    if wcs_row and wcs_row[0] == 1:
                        print(f"  Skipping (already WCS solved): {science_file.name}")
                        processed_count += 1
                        already_wcs = True

                if already_wcs:
                    continue

                # Calibrate: skip calibration if reduced file already exists
                already_calibrated = output_file.exists()
                if already_calibrated:
                    print(f"  Calibration already done, proceeding to plate solve: {science_file.name}")
                    calibration_ok = True
                else:
                    print(f"  Calibrating: {science_file.name}")
                    calibration_ok = self.calibrate_frame(science_file, bias_path, flat_path, output_file)

                if calibration_ok:
                    # Plate solve
                    print(f"  Plate solving: {science_file.name}")
                    solution = self.plate_solve_astap(output_file, fov_height=self.fov_height)
                    
                    # Record WCS solution
                    if self.dry_run:
                        print(f"  [DRY RUN] Would record WCS solution for {science_file.name}")
                    else:
                        cursor.execute('''
                            INSERT OR REPLACE INTO wcs 
                            (date, target_name, filter, filename, success, ra_deg, dec_deg, 
                             solve_time, num_stars, faintest_mag, fov_deg, error_message, timestamp)
                            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                        ''', (
                            date, target_name, filter_name, science_file.name,
                            1 if solution['success'] else 0,
                            solution.get('ra_deg'),
                            solution.get('dec_deg'),
                            solution.get('solve_time'),
                            solution.get('num_stars'),
                            solution.get('faintest_mag'),
                            solution.get('fov_deg'),
                            solution.get('error_message'),
                            solution['timestamp']
                        ))
                        self.conn.commit()  # Commit after each file so progress is preserved
                    
                    if solution['success']:
                        print(f"    ✓ Solved: RA={solution.get('ra_deg', 0):.4f}°, Dec={solution.get('dec_deg', 0):.4f}°")
                        # Optionally remove ASTAP generated .wcs and .ini files for tidiness
                        if self.cleanup:
                            wcs_path = output_file.with_suffix('.wcs')
                            ini_path = output_file.with_suffix('.ini')
                            try:
                                if self.dry_run:
                                    print(f"  [DRY RUN] Would remove: {wcs_path}")
                                    print(f"  [DRY RUN] Would remove: {ini_path}")
                                else:
                                    if wcs_path.exists():
                                        wcs_path.unlink()
                                        print(f"    Removed: {wcs_path}")
                                    if ini_path.exists():
                                        ini_path.unlink()
                                        print(f"    Removed: {ini_path}")
                            except Exception as e:
                                print(f"    Warning: cleanup failed: {e}")
                    else:
                        print(f"    ✗ Failed: {solution.get('error_message', 'Unknown error')}")
                        
                    processed_count += 1
                else:
                    print(f"    ✗ Calibration failed")            
            # Update target table
            if self.dry_run:
                print(f"  [DRY RUN] Would update target table with proc_bias={bias_date}, proc_flat={flat_date}")
            else:
                cursor.execute('''
                    UPDATE target 
                    SET proc_bias = ?, proc_flat = ?
                    WHERE date = ? AND target_name = ? AND filter = ?
                ''', (bias_date, flat_date, date, target_name, filter_name))
                self.conn.commit()  # Commit target table update
            print(f"  Processed {processed_count}/{len(science_files)} frames")
    
    def check_wcs_quality(self, nights=None):
        """Check consistency of WCS plate-solve results per target before Phase 4.

        For each (date, target_name, filter) group that has at least one successful
        solve, report statistics on num_stars and faintest_mag across all frames.
        Individual frames that deviate more than OUTLIER_SIGMA standard deviations
        from the group mean are flagged with quality_flag='outlier' in the wcs table
        so that Phase 5 can skip them automatically.  All other frames are marked
        quality_flag='ok'.
        """
        import statistics

        # 2-sigma threshold for per-frame outlier flagging
        OUTLIER_SIGMA = 2.0
        # CV threshold above which we warn at the group level
        CV_WARN = 0.20

        cursor = self.conn.cursor()

        if nights:
            placeholders = ','.join(['?' for _ in nights])
            cursor.execute(f'''
                SELECT date, target_name, filter,
                       COUNT(*) AS n,
                       AVG(num_stars) AS mean_stars, MIN(num_stars) AS min_stars, MAX(num_stars) AS max_stars,
                       AVG(faintest_mag) AS mean_mag, MIN(faintest_mag) AS min_mag, MAX(faintest_mag) AS max_mag
                FROM wcs
                WHERE success = 1 AND date IN ({placeholders})
                GROUP BY date, target_name, filter
                ORDER BY date, target_name, filter
            ''', nights)
        else:
            cursor.execute('''
                SELECT date, target_name, filter,
                       COUNT(*) AS n,
                       AVG(num_stars) AS mean_stars, MIN(num_stars) AS min_stars, MAX(num_stars) AS max_stars,
                       AVG(faintest_mag) AS mean_mag, MIN(faintest_mag) AS min_mag, MAX(faintest_mag) AS max_mag
                FROM wcs
                WHERE success = 1
                GROUP BY date, target_name, filter
                ORDER BY date, target_name, filter
            ''')

        rows = cursor.fetchall()

        if not rows:
            print("\n[WCS QUALITY] No successfully solved frames found.")
            return

        print(f"\n{'='*70}")
        print(f"WCS DATA QUALITY CHECK  ({len(rows)} target/filter combination(s))")
        print(f"{'='*70}")
        header = f"{'Date':<12} {'Target':<22} {'Filt':<5} {'N':>4} {'Outliers':>8}  " \
                 f"{'Stars avg':>9} {'min':>6} {'max':>6}  " \
                 f"{'FaintMag avg':>12} {'min':>6} {'max':>6}  {'Status'}"
        print(header)
        print('-' * len(header))

        total_flagged = 0

        for (date, target_name, filter_name, n,
             mean_stars, min_stars, max_stars,
             mean_mag, min_mag, max_mag) in rows:

            # Fetch all per-frame values for this group
            cursor.execute('''
                SELECT filename, num_stars, faintest_mag FROM wcs
                WHERE success = 1 AND date = ? AND target_name = ? AND filter = ?
            ''', (date, target_name, filter_name))
            frame_rows = cursor.fetchall()

            stars_vals = [r[1] for r in frame_rows if r[1] is not None]
            mag_vals   = [r[2] for r in frame_rows if r[2] is not None]

            stars_cv = (statistics.stdev(stars_vals) / mean_stars) if len(stars_vals) > 1 and mean_stars else 0
            mag_cv   = (statistics.stdev(mag_vals)   / mean_mag)   if len(mag_vals)   > 1 and mean_mag   else 0

            stars_sd = statistics.stdev(stars_vals) if len(stars_vals) > 1 else 0.0
            mag_sd   = statistics.stdev(mag_vals)   if len(mag_vals)   > 1 else 0.0

            # Tag each frame as 'ok' or 'outlier'
            outlier_count = 0
            for filename, ns, fm in frame_rows:
                is_outlier = False
                # Flag if num_stars is more than OUTLIER_SIGMA below the mean
                # (too few stars = clouds/tracking issue)
                if ns is not None and stars_sd > 0 and (mean_stars - ns) > OUTLIER_SIGMA * stars_sd:
                    is_outlier = True
                # Flag if faintest_mag is more than OUTLIER_SIGMA below the mean
                # (shallower depth = clouds reducing limiting magnitude)
                if fm is not None and mag_sd > 0 and (mean_mag - fm) > OUTLIER_SIGMA * mag_sd:
                    is_outlier = True
                flag = 'outlier' if is_outlier else 'ok'
                if is_outlier:
                    outlier_count += 1
                if not self.dry_run:
                    cursor.execute('''
                        UPDATE wcs SET quality_flag = ?
                        WHERE date = ? AND target_name = ? AND filter = ? AND filename = ?
                    ''', (flag, date, target_name, filter_name, filename))

            if not self.dry_run:
                self.conn.commit()
            total_flagged += outlier_count

            group_warnings = []
            if stars_cv > CV_WARN:
                group_warnings.append(f"stars CV={stars_cv:.0%}")
            if mag_cv > CV_WARN:
                group_warnings.append(f"mag CV={mag_cv:.0%}")
            if mean_stars is not None and mean_stars < 10:
                group_warnings.append("few stars")
            if outlier_count:
                group_warnings.append(f"{outlier_count} frame(s) flagged")

            status = "⚠ WARN: " + ", ".join(group_warnings) if group_warnings else "OK"

            stars_avg_str = f"{mean_stars:9.1f}" if mean_stars is not None else f"{'N/A':>9}"
            min_stars_str = f"{min_stars:6.0f}" if min_stars is not None else f"{'N/A':>6}"
            max_stars_str = f"{max_stars:6.0f}" if max_stars is not None else f"{'N/A':>6}"
            mag_avg_str   = f"{mean_mag:12.2f}" if mean_mag   is not None else f"{'N/A':>12}"
            min_mag_str   = f"{min_mag:6.2f}"   if min_mag    is not None else f"{'N/A':>6}"
            max_mag_str   = f"{max_mag:6.2f}"   if max_mag    is not None else f"{'N/A':>6}"

            print(f"{date:<12} {target_name:<22} {filter_name:<5} {n:>4} {outlier_count:>8}  "
                  f"{stars_avg_str} {min_stars_str} {max_stars_str}  "
                  f"{mag_avg_str} {min_mag_str} {max_mag_str}  {status}")

        print(f"{'='*70}")
        print(f"Outlier threshold: {OUTLIER_SIGMA:.0f}σ below group mean for num_stars or faintest_mag")
        print(f"CV warning threshold: {CV_WARN:.0%}  |  Total frames flagged as outlier: {total_flagged}")
        if total_flagged and not self.dry_run:
            print(f"  → Flagged frames will be skipped automatically in Phase 5")
        print(f"{'='*70}\n")

    def process_phase4_photometry(self, nights=None):
        """Process Phase 4: VSX queries and comparison star retrieval.
        
        Args:
            nights: List of night dates to process. If None, process all nights.
        """
        cursor = self.conn.cursor()
        
        # Get all targets that have been plate solved (have WCS data)
        if nights:
            placeholders = ','.join(['?' for _ in nights])
            cursor.execute(f'''
                SELECT DISTINCT date, target_name, filter
                FROM wcs
                WHERE success = 1 AND date IN ({placeholders})
                ORDER BY date, target_name, filter
            ''', nights)
        else:
            cursor.execute('''
                SELECT DISTINCT date, target_name, filter
                FROM wcs
                WHERE success = 1
                ORDER BY date, target_name, filter
            ''')
        
        targets = cursor.fetchall()
        
        if not targets:
            print("\nNo plate-solved targets found for Phase 4 processing")
            return
            
        print(f"\n{'='*60}")
        print(f"PHASE 4: Processing {len(targets)} target(s) for photometry")
        print(f"{'='*60}")
        
        for date, target_name, filter_name in targets:
            print(f"\nPhase 4: {date}/{target_name} (filter: {filter_name})")
            
            # Check if already processed
            cursor.execute('''
                SELECT apphot FROM target
                WHERE date = ? AND target_name = ? AND filter = ?
            ''', (date, target_name, filter_name))
            
            result = cursor.fetchone()
            # Skip if already processed (but allow reprocessing to update check_star_label)
            # Allow retrying transient VSP failures and targets whose previous
            # query used an obsolete endpoint or non-canonical target name.
            retryable_statuses = [None, '', 0, 'nocal', 'platesolved', 'ready', 'novsp', 'nocomps',
                                  'submitted', 'complete', 'report']
            if result and result[0] not in retryable_statuses:
                print(f"  Already processed (apphot={result[0]})")
                continue
            
            # Query VSX for target information
            # Strip 'V_' prefix if present (e.g., 'V_397 CMa' -> '397 CMa')
            vsx_search_name = target_name
            if target_name.startswith('V_'):
                vsx_search_name = target_name[2:].strip()
                print(f"  Querying VSX for {vsx_search_name} (stripped 'V_' prefix from {target_name})...")
            else:
                print(f"  Querying VSX for {target_name}...")
            vsx_info = self.query_vsx(vsx_search_name)
            
            if not vsx_info:
                print(f"  ✗ Target not found in VSX")
                if self.dry_run:
                    print(f"  [DRY RUN] Would update apphot status to 'novsx'")
                else:
                    cursor.execute('''
                        UPDATE target SET apphot = 'novsx'
                        WHERE date = ? AND target_name = ? AND filter = ?
                    ''', (date, target_name, filter_name))
                    self.conn.commit()
                continue
            
            print(f"  ✓ VSX: {vsx_info['name']} (AUID: {vsx_info['auid']})")
            print(f"    Type: {vsx_info['var_type']}, Period: {vsx_info['period']} d")
            print(f"    Mag: {vsx_info['mag_max']} - {vsx_info['mag_min']}")
            print(f"    Coordinates: RA={vsx_info['ra_deg']:.4f}°, Dec={vsx_info['dec_deg']:.4f}°")
            
            # Get a representative FITS file for this target/filter (using target_name as directory name)
            # Check if data_dir is already the night directory (avoid double-nesting)
            if self.data_dir.name == date:
                # data_dir IS the night directory
                light_dir = self.data_dir / 'Light' / target_name / 'Reduced_images'
            else:
                # Check if a night subdirectory exists within data_dir
                night_path = self.data_dir / date
                if night_path.exists():
                    light_dir = night_path / 'Light' / target_name / 'Reduced_images'
                else:
                    # data_dir might be pointing to parent of all nights, find the actual night
                    # Search up the tree for the data parent directory
                    data_parent = self.data_dir.parent / 'data'
                    if data_parent.exists():
                        light_dir = data_parent / date / 'Light' / target_name / 'Reduced_images'
                    else:
                        # Fall back to assuming data_dir contains the night
                        light_dir = self.data_dir / date / 'Light' / target_name / 'Reduced_images'
                
            if not light_dir.exists():
                print(f"  ✗ Reduced images directory not found: {light_dir}")
                continue
            
            fits_files = [f for f in light_dir.glob('*.fits') if self.get_filter_from_fits(f) == filter_name]
            if not fits_files:
                print(f"  ✗ No FITS files found")
                continue
            
            # Use first file for calculations
            sample_fits = fits_files[0]
            
            # Calculate time and airmass for the sample
            time_info = self.calculate_time_and_airmass(
                sample_fits, 
                vsx_info['ra_deg'], 
                vsx_info['dec_deg']
            )
            
            if time_info:
                print(f"  Time: JD={time_info['jd']:.5f}, HJD={time_info['hjd']:.5f}")
                print(f"  Airmass: {time_info['airmass']:.3f}, Alt={time_info['altitude']:.1f}°")
            
            # Get FOV from WCS
            fov = self.get_fov_from_wcs(sample_fits)
            if fov:
                print(f"  FOV: {fov:.1f} arcmin")
            else:
                print(f"  Warning: Could not determine FOV, using default 60 arcmin")
                fov = 60.0
            
            # Query VSP for comparison stars
            comp_stars = self.query_vsp_photometry(
                vsx_info['ra_deg'],
                vsx_info['dec_deg'],
                fov,
                vsx_info.get('name') or target_name
            )
            
            # Extract chart_id from comparison stars
            chart_id = None
            check_star_label = None
            if comp_stars and isinstance(comp_stars, list) and len(comp_stars) > 0:
                chart_id = comp_stars[0].get('chart_id')
            
            # Handle VSP service down
            if comp_stars == 'novsp':
                print(f"  ✗ VSP service unavailable")
                apphot_status = 'novsp'
            elif not comp_stars or len(comp_stars) == 0:
                print(f"  ✗ No comparison stars returned from VSP")
                apphot_status = 'nocomps'
            else:
                print(f"  ✓ VSP returned {len(comp_stars)} comparison stars")
                
                # Phase 5: Filter comparison stars by image bounds and magnitude
                filtered_stars = self.filter_comparison_stars(
                    comp_stars,
                    sample_fits,
                    vsx_info,
                    filter_name
                )
                
                if not filtered_stars or len(filtered_stars) == 0:
                    print(f"  ✗ No suitable comparison stars after filtering")
                    apphot_status = 'nocomps'
                else:
                    print(f"  ✓ {len(filtered_stars)} suitable comparison stars available")
                    apphot_status = 'ready'
                    
                    # Select check star to get AAVSO label
                    stars_dict = self.select_check_star(filtered_stars, vsx_info, filter_name)
                    if stars_dict and 'check_star' in stars_dict:
                        check_star = stars_dict['check_star']
                        check_star_label = check_star.get('aavso_label', None)
            
            # Extract variable star AUID from VSX info
            variable_auid = vsx_info.get('auid', None)
            
            # Update target table
            if self.dry_run:
                print(f"  [DRY RUN] Would update apphot status to '{apphot_status}'")
                if chart_id:
                    print(f"  [DRY RUN] Would save chart_id: {chart_id}")
                if variable_auid:
                    print(f"  [DRY RUN] Would save variable_auid: {variable_auid}")
                if check_star_label:
                    print(f"  [DRY RUN] Would save check_star_label: {check_star_label}")
            else:
                cursor.execute('''
                    UPDATE target SET apphot = ?, chart_id = ?, variable_auid = ?, check_star_label = ?
                    WHERE date = ? AND target_name = ? AND filter = ?
                ''', (apphot_status, chart_id, variable_auid, check_star_label, date, target_name, filter_name))
                
                self.conn.commit()
            print(f"  Updated apphot status: {apphot_status}")
            if chart_id:
                print(f"  Saved chart_id: {chart_id}")
            if variable_auid:
                print(f"  Saved variable_auid: {variable_auid}")
            if check_star_label:
                print(f"  Saved check_star_label: {check_star_label}")
    
    def check_cloudy_frames(self, photometry_table_file, sigma=3.0, max_passes=10):
        """Remove cloud-affected frames from a photometry table using iterative sigma-clipping
        on ``tot_C_cnts`` (total comparison-star flux).

        Clouds reduce the received flux, so only the *low* tail is clipped.  The
        algorithm iterates up to ``max_passes`` times: in each pass it computes the
        median and standard deviation of the surviving rows and discards any row
        whose ``tot_C_cnts`` is more than ``sigma`` σ below the median.  Iteration
        stops as soon as no new rows are removed.

        The table file is rewritten in-place with the surviving rows only.  A
        per-frame log and a summary are printed.

        Args:
            photometry_table_file: Path to the .tbl photometry file.
            sigma: Clipping threshold in units of σ below the median (default 3.0).
            max_passes: Maximum number of clipping passes (default 10).

        Returns:
            Tuple (n_kept, n_removed): counts of surviving and removed rows.
        """
        path = Path(photometry_table_file)
        if not path.exists():
            print(f"    ✗ check_cloudy_frames: file not found: {path}")
            return None, None

        with open(path, 'r') as f:
            lines = f.readlines()

        if len(lines) < 2:
            print(f"    ✗ check_cloudy_frames: table too short ({len(lines)} line(s))")
            return None, None

        header_line = lines[0]
        header = header_line.strip().split('\t')

        if 'tot_C_cnts' not in header:
            print(f"    ⚠ check_cloudy_frames: tot_C_cnts column not found — skipping cloud check")
            return None, None

        cnt_idx = header.index('tot_C_cnts')

        # Parse data rows — keep them as (raw_line, cnt_value)
        data_rows = []
        for line in lines[1:]:
            parts = line.strip().split('\t')
            if len(parts) <= cnt_idx:
                continue
            try:
                val = float(parts[cnt_idx])
            except ValueError:
                val = float('nan')
            data_rows.append((line, val))

        n_total = len(data_rows)
        surviving = list(range(n_total))  # indices into data_rows
        removed_indices = set()

        print(f"\n    Cloud-frame check on {n_total} rows (σ={sigma}, max {max_passes} passes)…")

        for pass_num in range(1, max_passes + 1):
            vals = np.array([data_rows[i][1] for i in surviving])
            if len(vals) == 0:
                break

            med = float(np.median(vals))
            std = float(np.std(vals))
            threshold = med - sigma * std

            newly_removed = [i for i in surviving if data_rows[i][1] < threshold]
            if not newly_removed:
                print(f"      Pass {pass_num}: no new outliers — converged (median={med:.1f}, σ={std:.1f}, threshold={threshold:.1f})")
                break

            for i in newly_removed:
                removed_indices.add(i)
                surviving.remove(i)
                # Determine a label for the frame: grab 'Label' or first column value
                parts = data_rows[i][0].strip().split('\t')
                frame_label = parts[0] if parts else f"row {i+1}"
                print(f"      Pass {pass_num}: removed frame {frame_label!r}  tot_C_cnts={data_rows[i][1]:.1f} < {threshold:.1f}")

            print(f"      Pass {pass_num}: removed {len(newly_removed)} frame(s), {len(surviving)} remaining (median={med:.1f}, σ={std:.1f}, threshold={threshold:.1f})")

        n_removed = len(removed_indices)
        n_kept = len(surviving)

        if n_removed == 0:
            print(f"    ✓ Cloud check: no cloudy frames detected ({n_total} frames retained)")
            return n_kept, 0

        print(f"    ✓ Cloud check: {n_removed} cloudy frame(s) removed, {n_kept} retained")

        if self.dry_run:
            print(f"    [DRY RUN] Would rewrite {path.name} with {n_kept} rows")
            return n_kept, n_removed

        # Rewrite the table with only surviving rows
        kept_lines = [header_line] + [data_rows[i][0] for i in surviving]
        with open(path, 'w') as f:
            f.writelines(kept_lines)
        print(f"    ✓ Rewrote {path.name} ({n_kept} rows)")

        return n_kept, n_removed

    def process_phase5_aperture_photometry(self, nights=None):
        """Process Phase 5: Execute aperture photometry on ready targets.
        
        Args:
            nights: List of night dates to process. If None, process all nights.
        """
        cursor = self.conn.cursor()
        
        # Include stale 'processing' rows so an interrupted run can be resumed.
        if nights:
            placeholders = ','.join(['?' for _ in nights])
            cursor.execute(f'''
                SELECT DISTINCT date, target_name, filter
                FROM target
                WHERE apphot IN ('ready', 'processing') AND date IN ({placeholders})
                ORDER BY date, target_name, filter
            ''', nights)
        else:
            cursor.execute('''
                SELECT DISTINCT date, target_name, filter
                FROM target
                WHERE apphot IN ('ready', 'processing')
                ORDER BY date, target_name, filter
            ''')
        
        targets = cursor.fetchall()
        
        if not targets:
            print("\nNo targets ready for aperture photometry")
            return
            
        print(f"\n{'='*60}")
        print(f"PHASE 5: Aperture photometry for {len(targets)} target(s)")
        print(f"{'='*60}")
        
        for date, target_name, filter_name in targets:
            print(f"\nPhase 5: {date}/{target_name} (filter: {filter_name})")
            
            # Get VSX information (re-query to have all data)
            vsx_info = self.query_vsx(target_name)
            if not vsx_info:
                print(f"  ✗ Target not found in VSX")
                if not self.dry_run:
                    cursor.execute('''
                        UPDATE target SET apphot = 'novsx'
                        WHERE date = ? AND target_name = ? AND filter = ?
                    ''', (date, target_name, filter_name))
                    self.conn.commit()
                continue
            
            # Get FITS files
            if self.data_dir.name == date:
                # data_dir IS the night directory
                light_dir = self.data_dir / 'Light' / target_name / 'Reduced_images'
            else:
                # Check if a night subdirectory exists within data_dir
                night_path = self.data_dir / date
                if night_path.exists():
                    light_dir = night_path / 'Light' / target_name / 'Reduced_images'
                else:
                    # data_dir might be pointing to parent of all nights, find the actual night
                    data_parent = self.data_dir.parent / 'data'
                    if data_parent.exists():
                        light_dir = data_parent / date / 'Light' / target_name / 'Reduced_images'
                    else:
                        light_dir = self.data_dir / date / 'Light' / target_name / 'Reduced_images'
            
            if not light_dir.exists():
                print(f"  ✗ Reduced images directory not found")
                continue
            
            fits_files = sorted([f for f in light_dir.glob('*.fits') if self.get_filter_from_fits(f) == filter_name])
            if not fits_files:
                print(f"  ✗ No FITS files found")
                continue

            # Exclude frames flagged as outliers by check_wcs_quality()
            cursor.execute('''
                SELECT filename FROM wcs
                WHERE date = ? AND target_name = ? AND filter = ? AND quality_flag = 'outlier'
            ''', (date, target_name, filter_name))
            outlier_basenames = {row[0] for row in cursor.fetchall()}
            if outlier_basenames:
                before = len(fits_files)
                fits_files = [f for f in fits_files if f.name not in outlier_basenames]
                print(f"  Excluded {before - len(fits_files)} outlier frame(s) (quality_flag='outlier')")

            if not fits_files:
                print(f"  ✗ All frames excluded as outliers — skipping target")
                continue

            print(f"  Found {len(fits_files)} images ({len(outlier_basenames)} outlier(s) excluded)" if outlier_basenames else f"  Found {len(fits_files)} images")
            
            # Get FOV and retrieve comparison stars
            sample_fits = fits_files[0]
            fov = self.get_fov_from_wcs(sample_fits)
            if not fov:
                fov = 60.0
            
            # Query VSP for comparison stars
            comp_stars = self.query_vsp_photometry(
                vsx_info['ra_deg'],
                vsx_info['dec_deg'],
                fov,
                vsx_info.get('name') or target_name
            )
            
            if not comp_stars or comp_stars == 'novsp':
                print(f"  ✗ Could not retrieve comparison stars")
                continue
            
            # Store original VSP data for transformation (before filtering/relabeling)
            vsp_catalog = {star.get('auid'): star for star in comp_stars if isinstance(comp_stars, list)}
            
            # Filter comparison stars
            filtered_stars = self.filter_comparison_stars(
                comp_stars,
                sample_fits,
                vsx_info,
                filter_name
            )
            
            if not filtered_stars or len(filtered_stars) == 0:
                print(f"  ✗ No suitable comparison stars")
                continue
            
            # Select check star and comparison stars
            stars_dict = self.select_check_star(filtered_stars, vsx_info)
            if not stars_dict:
                print(f"  ✗ Could not select check star")
                continue
            
            # Measure seeing profile for aperture sizing
            aperture_params = self.fit_psf_and_determine_aperture(sample_fits)
            if not aperture_params or not isinstance(aperture_params, dict):
                print(f"  ✗ Could not determine aperture parameters")
                continue
            
            # Perform aperture photometry
            output_file = light_dir / f"{target_name}_{filter_name}_photometry.tbl"
            self.update_target_status(date, target_name, filter_name, 'processing')
            result_file = self.perform_aperture_photometry(
                fits_files,
                stars_dict,
                vsx_info,
                aperture_params,
                filter_name,
                output_file
            )
            
            if result_file:
                print(f"  ✓ Photometry complete: {result_file.name}")

                # ── Cloud-frame rejection ────────────────────────────────────
                n_kept, n_cloud = self.check_cloudy_frames(result_file, sigma=self.cloud_sigma)
                if n_kept is not None and n_kept == 0:
                    print(f"  ✗ All frames removed by cloud check — skipping target")
                    self.update_target_status(date, target_name, filter_name, 'ready')
                    continue
                # ────────────────────────────────────────────────────────────

                # Create VSP matches dict for transformation
                vsp_matches = {}
                # Add T1 (variable star) with VSX info
                vsp_matches['T1'] = {
                    'auid': vsx_info.get('auid'),
                    'bands': {}  # Variable star - no catalog mags
                }
                
                # Add check star (T2)
                check_star = stars_dict.get('check_star', {})
                check_auid = check_star.get('auid')
                check_label = check_star.get('label', 'T2')
                if check_auid and check_auid in vsp_catalog:
                    vsp_matches[check_label] = vsp_catalog[check_auid]
                
                # Add comparison stars (C3, C4, etc.)
                for comp_star in stars_dict.get('comp_stars', []):
                    comp_auid = comp_star.get('auid')
                    comp_label = comp_star.get('label')
                    if comp_auid and comp_label and comp_auid in vsp_catalog:
                        vsp_matches[comp_label] = vsp_catalog[comp_auid]
                
                print(f"  VSP matches created: {len(vsp_matches)} stars")
                for label, data in list(vsp_matches.items())[:3]:  # Show first 3
                    bands_dict = data.get('bands', {})
                    if isinstance(bands_dict, dict):
                        bands_str = ', '.join([f"{b}={v:.2f}" for b, v in bands_dict.items()])
                    else:
                        bands_str = "none"
                    print(f"    {label}: {data.get('auid')} - bands: {bands_str}")
                
                # Transform to standard magnitudes
                print(f"\n  Performing magnitude transformation...")
                transform_result = self.transform_to_standard_magnitudes(
                    result_file,
                    vsp_matches,
                    color_basis='auto'  # Auto-select best available color index
                )
                
                if transform_result and transform_result.get('success'):
                    print(f"  ✓ Transformation successful")
                    print(f"    ZP={transform_result['zero_point']:.3f}, k={transform_result['color_coefficient']:.3f}, RMS={transform_result['rms']:.3f}")
                else:
                    print(f"  ⚠ Transformation failed, AAVSO report will use instrumental magnitudes")
                
                self.update_target_status(date, target_name, filter_name, 'completed')
            else:
                print(f"  ✗ Photometry failed")
                self.update_target_status(date, target_name, filter_name, 'ready')
    
    def process_phase6_aavso_reports(self, obscode='KSCA', date_type='HJD', obstype='CCD', notes='', nights=None):
        """Process Phase 6: Generate AAVSO extended format reports from photometry tables.
        
        Args:
            obscode: Observer code
            date_type: 'JD' or 'HJD'
            obstype: Observation type (default: CCD)
            notes: Additional notes
            nights: List of night dates to process. If None, process all nights.
        """
        cursor = self.conn.cursor()
        
        # Get all targets ready for AAVSO report generation
        if nights:
            placeholders = ','.join(['?' for _ in nights])
            cursor.execute(f'''
                SELECT DISTINCT date, target_name, filter
                FROM target
                WHERE apphot IN ('ready', 'completed', 'validate', 'complete', 'report', 'submitted') AND date IN ({placeholders})
                ORDER BY date, target_name, filter
            ''', nights)
        else:
            cursor.execute('''
                SELECT DISTINCT date, target_name, filter
                FROM target
                WHERE apphot IN ('ready', 'completed', 'validate', 'complete', 'report', 'submitted')
                ORDER BY date, target_name, filter
            ''')
        
        targets = cursor.fetchall()
        
        if not targets:
            print("\nNo targets ready for AAVSO report generation")
            return
            
        print(f"\n{'='*60}")
        print(f"PHASE 6: AAVSO report generation for {len(targets)} target(s)")
        print(f"{'='*60}")
        
        for date, target_name, filter_name in targets:
            print(f"\nPhase 6: {date}/{target_name} (filter: {filter_name})")
            
            # Find photometry table
            if self.data_dir.name == date:
                # data_dir IS the night directory
                light_dir = self.data_dir / 'Light' / target_name / 'Reduced_images'
            else:
                # Check if a night subdirectory exists within data_dir
                night_path = self.data_dir / date
                if night_path.exists():
                    light_dir = night_path / 'Light' / target_name / 'Reduced_images'
                else:
                    # data_dir might be pointing to parent of all nights, find the actual night
                    data_parent = self.data_dir.parent / 'data'
                    if data_parent.exists():
                        light_dir = data_parent / date / 'Light' / target_name / 'Reduced_images'
                    else:
                        light_dir = self.data_dir / date / 'Light' / target_name / 'Reduced_images'
            
            if not light_dir.exists():
                print(f"  ✗ Reduced images directory not found")
                continue
            
            # Look for photometry table (prefer transformed if available)
            phot_table_transformed = light_dir / f"{target_name}_{filter_name}_photometry_transformed.tbl"
            phot_table_original = light_dir / f"{target_name}_{filter_name}_photometry.tbl"
            
            if phot_table_transformed.exists():
                phot_table = phot_table_transformed
                print(f"  Found transformed photometry table: {phot_table.name}")
            elif phot_table_original.exists():
                phot_table = phot_table_original
                print(f"  Found photometry table: {phot_table.name}")
            else:
                print(f"  ✗ Photometry table not found")
                continue
            
            # Get VSP chart ID, variable AUID, and check star label from database (from Phase 4)
            cursor.execute('''
                SELECT chart_id, variable_auid, check_star_label FROM target
                WHERE date = ? AND target_name = ? AND filter = ?
            ''', (date, target_name, filter_name))
            
            result = cursor.fetchone()
            chart_id = result[0] if result and result[0] else 'NA'
            variable_auid = result[1] if result and result[1] else None
            check_star_label = result[2] if result and result[2] else None
            
            # Create AAVSO report
            report_file = self.create_aavso_report(
                phot_table,
                obscode=obscode,
                chart_id=chart_id,
                variable_auid=variable_auid,
                check_star_label=check_star_label,
                notes=notes,
                date_type=date_type,
                obstype=obstype
            )
            
            if report_file:
                # Move report to the target directory
                if not self.dry_run and report_file.exists():
                    import shutil
                    dest_file = light_dir / report_file.name
                    shutil.move(str(report_file), str(dest_file))
                    print(f"  ✓ AAVSO report saved: {dest_file.name}")
                    
                    # Update database status
                    cursor.execute('''
                        UPDATE target SET apphot = 'report'
                        WHERE date = ? AND target_name = ? AND filter = ?
                    ''', (date, target_name, filter_name))
                    self.conn.commit()
                else:
                    print(f"  ✓ AAVSO report created: {report_file.name}")
            else:
                print(f"  ✗ AAVSO report generation failed")
        
    def run(self, phase3_only=False, phase4_only=False, phase5_only=False, phase6_only=False, 
            obscode='KSCA', scan_only=False, wcs_only=False, nights_limit=None):
        """
        Main pipeline execution.
        
        Args:
            phase3_only: If True, skip phases 1 & 2 and only process science targets (WCS solving)
            phase4_only: If True, skip phases 1-3 and only process photometry setup
            phase5_only: If True, skip phases 1-4 and only process aperture photometry
            phase6_only: If True, skip phases 1-5 and only generate AAVSO reports
            obscode: AAVSO observer code for reports (default: KSCA)
            scan_only: If True, stop after phases 1 & 2 (directory scan and calibration)
            wcs_only: If True, stop after phase 3 (plate solving)
        """
        print(f"Starting Wombat Pipeline")
        print(f"Data directory: {self.data_dir}")
        
        if not self.data_dir.exists():
            print(f"Error: Data directory {self.data_dir} does not exist")
            return
            
        self.setup_database()
        
        # Check if data_dir itself is a night directory first
        has_cal_or_light = (
            (self.data_dir / 'Flat').exists() or 
            (self.data_dir / 'Light').exists() or 
            (self.data_dir / 'Bias').exists() or
            (self.data_dir / 'FLAT').exists() or
            (self.data_dir / 'LIGHT').exists()
        )
        
        # Determine which nights to process based on data_dir
        night_names = None
        if has_cal_or_light:
            # data_dir IS a single night directory
            night_names = [self.data_dir.name]
        
        if phase6_only:
            # Skip everything and just do Phase 6
            self.process_phase6_aavso_reports(obscode=obscode, nights=night_names)
        elif phase5_only:
            # Skip everything and just do Phase 5
            self.process_phase5_aperture_photometry(nights=night_names)
        elif phase4_only:
            # Skip everything and just do Phase 4
            self.check_wcs_quality(nights=night_names)
            self.process_phase4_photometry(nights=night_names)
        elif phase3_only:
            # Skip phases 1 & 2, only process science targets (Phase 3)
            self.process_science_targets(night_names)
        else:
            # Full pipeline: all phases
            # has_cal_or_light already determined above
            
            if has_cal_or_light:
                # data_dir IS the night directory
                print(f"\nProcessing single night directory: {self.data_dir.name}")
                night_dirs = [self.data_dir]
            else:
                # data_dir contains night subdirectories
                night_dirs = [d for d in self.data_dir.iterdir() if d.is_dir()]
                night_dirs.sort()
                print(f"\nFound {len(night_dirs)} night directories")
                
                # Apply nights limit if specified
                if nights_limit and nights_limit > 0:
                    original_count = len(night_dirs)
                    night_dirs = night_dirs[:nights_limit]
                    print(f"  Limited to {len(night_dirs)} nights (--nights-limit={nights_limit})")
            
            # Extract night names for filtering in phase 3
            night_names = [night_dir.name for night_dir in night_dirs]
            
            for night_dir in night_dirs:
                self.process_night(night_dir)
                
            print("\n" + "="*60)
            print("Phase 1 & 2: Directory scan and calibration complete!")
            print("="*60)
            
            # If scan_only mode, stop here
            if scan_only:
                print("\n[SCAN ONLY MODE] Stopping after directory scan and database population.")
                print("Database has been updated with calibration information.")
                print("Use without --scan-only to continue with science target processing.")
                return
            
            # Phase 3: Process science targets (only for nights we just scanned)
            self.process_science_targets(night_names)

            if wcs_only:
                print("\n" + "="*60)
                print("Phase 3: Plate solving complete!")
                print("="*60)
                print("\n[WCS ONLY MODE] Stopping after plate solving.")
                print("Use without --wcs-only to continue with photometry.")
                self.print_summary()
                return

            # Phase 4: Photometry setup (preceded by data quality check)
            self.check_wcs_quality(nights=night_names)
            self.process_phase4_photometry(nights=night_names)
            
            # Phase 5: Aperture photometry
            self.process_phase5_aperture_photometry(nights=night_names)
            
            # Phase 6: AAVSO report generation
            self.process_phase6_aavso_reports(obscode=obscode, nights=night_names)
        
        print("\n" + "="*60)
        print("Pipeline processing complete!")
        print("="*60)
        
    def print_summary(self):
        """Print summary of database contents."""
        cursor = self.conn.cursor()
        
        print("\nTarget Summary:")
        cursor.execute('SELECT date, target_name, filter, num_images FROM target ORDER BY date, target_name, filter')
        targets = cursor.fetchall()
        for date, target, filt, num_imgs in targets:
            print(f"  {date} - {target} ({filt}): {num_imgs} images")
            
        print("\nCalibration Summary:")
        cursor.execute('SELECT date, cal_type, filter, num_images FROM cal ORDER BY date, cal_type, filter')
        cals = cursor.fetchall()
        for date, cal_type, filt, num in cals:
            if filt:
                print(f"  {date} - {cal_type} ({filt}): {num} images")
            else:
                print(f"  {date} - {cal_type}: {num} images")
                
    def reset_to_phase(self, phase, nights=None):
        """Reset database state so the pipeline can be re-run from the given phase.

        Phase 4 — resets VSX/VSP lookup fields so Phase 4 will re-run:
                   clears chart_id, variable_auid, check_star_label and sets
                   apphot back to 'platesolved' for any target that has WCS.
        Phase 5 — sets apphot back to 'ready' for targets currently at
                   'validate' (or later non-terminal states) so Phase 5 will
                   re-run photometry.
        Phase 6 — sets apphot back to 'validate' for targets currently at
                   'submitted'/'complete'/'report' so Phase 6 will regenerate
                   AAVSO reports.

        Args:
            phase: Integer 4, 5, or 6.
            nights: Optional list of night date strings to limit the reset.
                    If None, all nights in the database are affected.
        """
        if phase not in (4, 5, 6):
            print(f"  ✗ --reset-phase only supports phases 4, 5, or 6 (got {phase})")
            return

        cursor = self.conn.cursor()

        # Build optional night filter fragment
        if nights:
            placeholders = ','.join(['?' for _ in nights])
            night_clause = f" AND date IN ({placeholders})"
            night_args = list(nights)
        else:
            night_clause = ""
            night_args = []

        if phase == 4:
            # Targets that have been plate-solved (wcs.success=1) are eligible
            cursor.execute(f'''
                UPDATE target
                SET apphot      = 'platesolved',
                    chart_id    = NULL,
                    variable_auid = NULL,
                    check_star_label = NULL
                WHERE date IN (
                    SELECT DISTINCT date FROM wcs WHERE success = 1{night_clause}
                )
                {"AND date IN (" + placeholders + ")" if nights else ""}
            ''', night_args + night_args)  # night_args used twice: subquery + outer
            affected = cursor.rowcount
            label = "Phase 4 (VSX/VSP lookup)"
            back_to = "'platesolved'"

        elif phase == 5:
            # Any target that has moved past 'ready' (photometry ran once)
            states = ('processing', 'completed', 'validate', 'submitted', 'complete', 'report')
            placeholders_states = ','.join(['?' for _ in states])
            cursor.execute(f'''
                UPDATE target
                SET apphot = 'ready'
                WHERE apphot IN ({placeholders_states}){night_clause}
            ''', list(states) + night_args)
            affected = cursor.rowcount
            label = "Phase 5 (aperture photometry)"
            back_to = "'ready'"

        else:  # phase == 6
            states = ('submitted', 'complete', 'report')
            placeholders_states = ','.join(['?' for _ in states])
            cursor.execute(f'''
                UPDATE target
                SET apphot = 'validate'
                WHERE apphot IN ({placeholders_states}){night_clause}
            ''', list(states) + night_args)
            affected = cursor.rowcount
            label = "Phase 6 (AAVSO report)"
            back_to = "'validate'"

        if not self.dry_run:
            self.conn.commit()

        night_desc = f" for nights: {', '.join(nights)}" if nights else " (all nights)"
        prefix = "[DRY RUN] Would reset" if self.dry_run else "Reset"
        print(f"  {prefix} {affected} target(s){night_desc} → ready to re-run {label}")
        print(f"  apphot set back to {back_to}")
        if self.dry_run:
            print("  (no changes written — remove --dry-run to apply)")

    def close(self):
        """Close database connection."""
        if self.conn:
            self.conn.close()


if __name__ == '__main__':
    import argparse
    
    # Set UTF-8 encoding for console output on Windows
    if sys.platform == 'win32':
        sys.stdout.reconfigure(encoding='utf-8')
        sys.stderr.reconfigure(encoding='utf-8')
    
    parser = argparse.ArgumentParser(description='Wombat Pipeline - Astronomical data processing')
    parser.add_argument('--dry-run', action='store_true', 
                        help='Show what would be done without modifying files or database')
    parser.add_argument('--data-dir', default='./data', 
                        help='Root directory containing night subdirectories (default: ./data)')
    parser.add_argument('--db-path', default='wombatpipeline.db', 
                        help='Path to SQLite database (default: wombatpipeline.db)')
    parser.add_argument('--astap-path', default='C:/Program Files/astap/astap_cli.exe',
                        help='Path to ASTAP CLI executable (default: C:/Program Files/astap/astap_cli.exe)')
    parser.add_argument('--cleanup', action='store_true',
                        help='Remove ASTAP-generated .ini and .wcs files after successful plate solving')
    parser.add_argument('--phase3-only', action='store_true', 
                        help='Skip phases 1 & 2, only process science targets')
    parser.add_argument('--phase4-only', action='store_true', 
                        help='Skip phases 1-3, only process photometry setup')
    parser.add_argument('--phase5-only', action='store_true', 
                        help='Skip phases 1-4, only process aperture photometry')
    parser.add_argument('--phase6-only', action='store_true', 
                        help='Skip phases 1-5, only generate AAVSO reports')
    parser.add_argument('--obscode', default='KSCA',
                        help='AAVSO observer code for reports (default: KSCA)')
    parser.add_argument('--mastercalproc', action='store_true',
                        help='Only scan directories and populate database (stop after phase 1 & 2)')
    parser.add_argument('--ffwcsproc', action='store_true',
                        help='Run phases 1, 2 & 3 (calibration + plate solving) then stop')
    parser.add_argument('--wcs-quality', action='store_true',
                        help='Print WCS data quality report (num_stars and faintest_mag consistency per target) then exit')
    parser.add_argument('--reset-phase', type=int, choices=[4, 5, 6], metavar='{4,5,6}',
                        help='Reset database state so the pipeline can be re-run from this phase '
                             '(4=redo VSX/VSP lookup, 5=redo photometry, 6=redo AAVSO reports). '
                             'Combine with --data-dir to limit to one night.')
    parser.add_argument('--max-workers', type=int, default=None,
                        help='Maximum number of parallel workers (default: CPU count)')
    parser.add_argument('--nights-limit', type=int, default=None,
                        help='Limit number of nights to process (default: all)')
    parser.add_argument('--fov-height', type=float, default=None,
                        help='Field of view height in arcminutes (image scale). Use this if ASTAP fails to solve due to changed image scale. Example: --fov-height 120')
    parser.add_argument('--fov-auto', action='store_true',
                        help='Use ASTAP auto-detection for field of view height (useful when image scale varies)')
    parser.add_argument('--cloud-sigma', type=float, default=3.0,
                        help='Sigma threshold for cloud-frame rejection on tot_C_cnts (default: 3.0). '
                             'Frames below (median - N*sigma) are removed from the photometry table.')

    args = parser.parse_args()
    
    pipeline = WombatPipeline(
        data_dir=args.data_dir,
        db_path=args.db_path,
        astap_path=args.astap_path,
        dry_run=args.dry_run,
        cleanup=args.cleanup,
        max_workers=args.max_workers
    )
    if args.fov_height:
        pipeline.fov_height = args.fov_height
        print(f"Using custom FOV height: {args.fov_height}' (arcminutes)")
    elif args.fov_auto:
        pipeline.fov_height = 'auto'
        print(f"Using ASTAP auto-detection for FOV height")
    pipeline.cloud_sigma = args.cloud_sigma
    if args.cloud_sigma != 3.0:
        print(f"Cloud-frame rejection sigma: {args.cloud_sigma}")
    try:
        if args.reset_phase:
            pipeline.setup_database()
            from pathlib import Path as _Path
            _data_dir = _Path(args.data_dir)
            _has_cal = any(_data_dir.glob('Bias*')) or any(_data_dir.glob('Flat*')) \
                       or any(_data_dir.glob('Light*')) or any(_data_dir.glob('LIGHT*'))
            if _has_cal:
                _nights = [_data_dir.name]
            else:
                _nights = [d.name for d in sorted(_data_dir.iterdir()) if d.is_dir()]
            pipeline.reset_to_phase(args.reset_phase, nights=_nights)
        elif args.wcs_quality:
            pipeline.setup_database()
            # Determine night scope from --data-dir the same way run() does
            from pathlib import Path as _Path
            _data_dir = _Path(args.data_dir)
            _has_cal = any(_data_dir.glob('*/calibration')) or any(_data_dir.glob('*ias*')) \
                       or any(_data_dir.glob('Bias*')) or any(_data_dir.glob('Flat*')) \
                       or any(_data_dir.glob('Dark*')) or any(_data_dir.glob('Light*'))
            if _has_cal:
                _nights = [_data_dir.name]
            else:
                _nights = [d.name for d in sorted(_data_dir.iterdir()) if d.is_dir()]
            pipeline.check_wcs_quality(nights=_nights)
        else:
            pipeline.run(phase3_only=args.phase3_only, phase4_only=args.phase4_only, 
                         phase5_only=args.phase5_only, phase6_only=args.phase6_only,
                         obscode=args.obscode, scan_only=args.mastercalproc, wcs_only=args.ffwcsproc,
                         nights_limit=args.nights_limit)
    finally:
        pipeline.close()
