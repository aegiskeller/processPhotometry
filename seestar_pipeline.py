#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Seestar S50 telescope data processing pipeline.
Handles WCS solving and aperture photometry for Seestar data (no bias/flat calibration).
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
    PHOTUTILS_AVAILABLE = True
except ImportError:
    PHOTUTILS_AVAILABLE = False
    print("Warning: photutils not installed. Aperture photometry will not be available.")

try:
    from scipy.optimize import curve_fit
    SCIPY_AVAILABLE = True
except ImportError:
    SCIPY_AVAILABLE = False


class SeestarPipeline:
    def __init__(self, data_dir='./data/Seestar', db_path='seestar_pipeline.db', 
                 astap_path='C:/Program Files/astap/astap_cli.exe', dry_run=False, max_workers=None):
        """
        Initialize the Seestar S50 pipeline.
        
        Args:
            data_dir: Root directory containing Seestar night subdirectories (default: ./data/Seestar)
            db_path: Path to SQLite database (default: seestar_pipeline.db)
            astap_path: Path to ASTAP CLI executable (default: C:/Program Files/astap/astap_cli.exe)
            dry_run: If True, show what would be done without modifying files or database
            max_workers: Maximum number of parallel workers (default: CPU count)
        """
        self.data_dir = Path(data_dir)
        self.db_path = db_path
        self.astap_path = astap_path
        self.conn = None
        self.dry_run = dry_run
        self.max_workers = max_workers if max_workers else os.cpu_count()
        self.fov_height = None  # Field of view height in arcminutes (will be detected)
        
        if self.dry_run:
            print("="*60)
            print("SEESTAR DRY RUN MODE - No files or database will be modified")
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
                filter TEXT DEFAULT 'IRCUT',
                num_images INTEGER DEFAULT 0,
                wcs_solved INTEGER DEFAULT 0,
                apphot INTEGER DEFAULT 0,
                submitted INTEGER DEFAULT 0,
                chart_id TEXT,
                variable_auid TEXT,
                check_star_label TEXT,
                PRIMARY KEY (date, target_name, filter)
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
                PRIMARY KEY (date, target_name, filter, filename)
            )
        ''')
        
        # Create photometry results table
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS photometry (
                date TEXT NOT NULL,
                target_name TEXT NOT NULL,
                filter TEXT,
                filename TEXT NOT NULL,
                jd REAL,
                hjd REAL,
                airmass REAL,
                variable_mag REAL,
                variable_error REAL,
                check_mag REAL,
                check_error REAL,
                comp_mag REAL,
                num_comp_stars INTEGER,
                zero_point REAL,
                PRIMARY KEY (date, target_name, filter, filename)
            )
        ''')
        
        self.conn.commit()
        print(f"Seestar database setup complete: {self.db_path}")
        
    def get_filter_from_fits(self, fits_path):
        """
        Extract filter information from FITS header.
        Seestar uses IRCUT filter by default, but may have no FILTER keyword.
        
        Args:
            fits_path: Path to FITS file
            
        Returns:
            Filter name (defaults to 'IRCUT' for Seestar)
        """
        try:
            with fits.open(fits_path) as hdul:
                header = hdul[0].header
                # Try common filter header keywords
                for key in ['FILTER', 'FILTER1', 'FILTNAM', 'FILT']:
                    if key in header:
                        filter_val = header[key].strip()
                        if filter_val:
                            return filter_val
                # Check filename for filter info
                filename = Path(fits_path).name
                if 'IRCUT' in filename.upper():
                    return 'IRCUT'
        except Exception as e:
            print(f"Warning: Could not read filter from {fits_path}: {e}")
        # Default to IRCUT for Seestar
        return 'IRCUT'
        
    def count_images(self, directory):
        """Count FITS images in a directory."""
        if not directory.exists():
            return 0
        return len(list(directory.glob('*.fits')))
    
    def process_night(self, night_dir):
        """
        Process all targets from a single night directory.
        Seestar structure: YYYY-MM-DD/LIGHT/TargetName/*.fits
        
        Args:
            night_dir: Path to night directory (e.g., 2024-09-01)
        """
        night_dir = Path(night_dir)
        date = night_dir.name
        
        print(f"\n{'='*60}")
        print(f"Processing Seestar night: {date}")
        print(f"{'='*60}")
        
        # Look for LIGHT directory
        light_dir = night_dir / 'LIGHT'
        if not light_dir.exists():
            print(f"No LIGHT directory found in {night_dir}")
            return
        
        # Process each target directory
        target_dirs = [d for d in light_dir.iterdir() if d.is_dir()]
        
        if not target_dirs:
            print(f"No target directories found in {light_dir}")
            return
        
        for target_dir in sorted(target_dirs):
            target_name = target_dir.name
            print(f"\n--- Processing target: {target_name} ---")
            
            # Count images
            fits_files = sorted(target_dir.glob('*.fits'))
            num_images = len(fits_files)
            
            if num_images == 0:
                print(f"No FITS files found for {target_name}")
                continue
            
            print(f"Found {num_images} images")
            
            # Get filter from first file
            filter_name = self.get_filter_from_fits(fits_files[0]) if fits_files else 'IRCUT'
            
            # Update database
            if not self.dry_run:
                cursor = self.conn.cursor()
                cursor.execute('''
                    INSERT OR REPLACE INTO target (date, target_name, filter, num_images)
                    VALUES (?, ?, ?, ?)
                ''', (date, target_name, filter_name, num_images))
                self.conn.commit()
            else:
                print(f"[DRY RUN] Would insert/update target: {date}/{target_name}/{filter_name} ({num_images} images)")
    
    def scan_all_nights(self):
        """Scan all night directories and populate database."""
        if not self.data_dir.exists():
            print(f"Data directory does not exist: {self.data_dir}")
            return
        
        # Find all night directories (YYYY-MM-DD format)
        night_dirs = sorted([d for d in self.data_dir.iterdir() 
                           if d.is_dir() and re.match(r'\d{4}-\d{2}-\d{2}', d.name)])
        
        print(f"Found {len(night_dirs)} night directories")
        
        for night_dir in night_dirs:
            self.process_night(night_dir)
    
    def _extract_green_channel(self, fits_file):
        """
        Extract green channel from raw Bayer pattern image for plate solving.
        Saves to a 'Reduced' subdirectory.
        
        Args:
            fits_file: Path to raw FITS file with Bayer pattern
            
        Returns:
            Path to green channel FITS file in Reduced subdirectory
        """
        from astropy.io import fits as astropyFits
        import numpy as np
        
        fits_path = Path(fits_file)

        # If this is already a green-channel file, don't re-extract
        if fits_path.name.endswith('_g.fits'):
            return fits_path
        
        with astropyFits.open(fits_path) as hdul:
            primary = hdul[0]
            data = primary.data.astype(np.float32)
            header = primary.header.copy()
            
            bayer_pat = header.get('BAYERPAT', None)
            
            # Only process if Bayer pattern is present
            if bayer_pat and len(data.shape) == 2:
                # Create Reduced subdirectory if it doesn't exist
                reduced_dir = fits_path.parent / 'Reduced'
                reduced_dir.mkdir(exist_ok=True)
                
                # Create file path in Reduced directory with _g suffix
                green_stem = fits_path.stem if not fits_path.stem.endswith('_g') else fits_path.stem[:-2]
                green_file = reduced_dir / (green_stem + '_g.fits')
                
                # If green file already exists, return it (don't re-extract)
                if green_file.exists():
                    return green_file
                
                # RGGB pattern:
                # R  G1
                # G2 B
                # Green channel is the average of G1 and G2
                # G1 is at odd rows, even columns (1::2, 1::2)
                # G2 is at even rows, odd columns (0::2, 1::2)
                
                if bayer_pat == 'RGGB':
                    g1 = data[1::2, 1::2]  # G at odd rows, even cols
                    g2 = data[0::2, 1::2]  # G at even rows, odd cols
                    g_channel = (g1 + g2) / 2.0
                else:
                    # Fallback: just return original (shouldn't reach here usually)
                    return fits_path
                
                # Convert back to uint16
                g_channel = g_channel.astype(np.uint16)
                
                # Update header with new dimensions
                header['NAXIS1'] = g_channel.shape[1]
                header['NAXIS2'] = g_channel.shape[0]
                header['COMMENT'] = 'Green channel extracted from Bayer pattern'
                
                hdu = astropyFits.PrimaryHDU(g_channel, header=header)
                hdu.writeto(green_file, overwrite=True)
                
                return green_file
        
        return fits_path  # Fallback if not a Bayer pattern image

    def plate_solve_astap(self, fits_file, fov_height=None):
        """
        Plate solve a FITS file using ASTAP with auto FOV detection.
        Automatically extracts green channel from raw Bayer pattern images.
        
        Args:
            fits_file: Path to FITS file
            fov_height: Optional fallback FOV height (in arcminutes, not used with auto mode)
            
        Returns:
            dict with results including success status, RA, Dec, solve time, etc.
        """
        fits_file = Path(fits_file)
        result = {
            'filename': fits_file.name,
            'success': False,
            'ra_deg': None,
            'dec_deg': None,
            'solve_time': None,
            'num_stars': None,
            'faintest_mag': None,
            'fov_deg': None,
            'error_message': None
        }
        
        if not fits_file.exists():
            result['error_message'] = "File does not exist"
            return result
        
        # Seestar S50 has a fixed FOV of approximately 1.27° (76.2 arcminutes)
        # This can be safely set as a CLI parameter for faster, more reliable solving
        if fov_height is None:
            if self.fov_height:
                fov_height = self.fov_height
            else:
                # Default FOV for Seestar S50: 1.27 degrees (76.2 arcminutes)
                fov_height = 76.2  # arcminutes (vertical FOV)
        
        print(f"Plate solving: {fits_file.name}")
        if self.dry_run:
            print(f"[DRY RUN] Would plate solve {fits_file.name} with FOV={fov_height/60.0:.2f}°")
            result['success'] = True
            result['ra_deg'] = 180.0
            result['dec_deg'] = 45.0
            result['fov_deg'] = fov_height / 60.0
            return result
        
        # Extract green channel for raw Bayer images unless already green file
        solve_file = fits_file
        try:
            if not fits_file.name.endswith('_g.fits'):
                solve_file = self._extract_green_channel(fits_file)
                if solve_file != fits_file:
                    print(f"  Using green channel for solving: {solve_file.name}")
            else:
                solve_file = fits_file
        except Exception as e:
            print(f"  Warning: Could not extract green channel: {e}")
            solve_file = fits_file
        
        # Use ASTAP with fixed FOV for Seestar S50 (faster and more reliable than auto)
        try:
            # ASTAP command with fixed FOV parameter
            cmd = [
                self.astap_path,
                '-f', str(solve_file),
                '-fov', str(fov_height / 60.0),  # Convert arcminutes to degrees
                '-z', '0',  # No image updates
            ]
            
            start_time = datetime.now()
            try:
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
            except (subprocess.TimeoutExpired, KeyboardInterrupt):
                # ASTAP timeout - likely a problematic image, skip it
                return result
            
            solve_time = (datetime.now() - start_time).total_seconds()
            
            # Check for .wcs file (indicates success)
            # If we solved using green channel, WCS will be in the green file
            wcs_file = solve_file.with_suffix('.wcs')
            ini_file = solve_file.with_suffix('.ini')
            
            if wcs_file.exists():
                # Parse WCS sidecar file for solution keywords
                wcs_data = {}
                try:
                    with open(wcs_file, 'r') as f:
                        for line in f:
                            if '=' in line:
                                key, val = line.split('=', 1)
                                wcs_data[key.strip()] = val.split('/')[0].strip()
                except Exception:
                    pass

                result['success'] = True
                try:
                    result['ra_deg'] = float(wcs_data.get('CRVAL1', 0))
                    result['dec_deg'] = float(wcs_data.get('CRVAL2', 0))
                except Exception:
                    result['ra_deg'] = result['ra_deg'] or 0.0
                    result['dec_deg'] = result['dec_deg'] or 0.0
                result['solve_time'] = solve_time
                result['fov_deg'] = fov_height / 60.0  # Use the known FOV

                # Parse .ini file for additional stats if available
                if ini_file.exists():
                    try:
                        with open(ini_file, 'r') as f:
                            ini_content = f.read()
                        stars_match = re.search(r'nr_stars=(\d+)', ini_content)
                        if stars_match:
                            result['num_stars'] = int(stars_match.group(1))
                        mag_match = re.search(r'faintest_mag=([\d.]+)', ini_content)
                        if mag_match:
                            result['faintest_mag'] = float(mag_match.group(1))
                    except Exception:
                        pass

                print(f"✓ Solved in {solve_time:.1f}s - RA: {result['ra_deg']:.4f}°, Dec: {result['dec_deg']:.4f}°")

                # Copy WCS back to original file if we used green channel
                if solve_file != fits_file:
                    original_wcs = fits_file.with_suffix('.wcs')
                    try:
                        import shutil
                        shutil.copy2(wcs_file, original_wcs)
                    except Exception:
                        pass

                return result
                
        except subprocess.TimeoutExpired:
            result['error_message'] = "Timeout (120s)"
            print(f"✗ Timeout after 120 seconds")
        except Exception as e:
            result['error_message'] = str(e)
            print(f"✗ Error: {e}")
        
        if not result['success']:
            print(f"✗ Failed to solve {fits_file.name}")
            if result['error_message'] is None:
                result['error_message'] = "Plate solving failed"
        
        return result
    
    def solve_wcs_for_target(self, date, target_name, filter_name='IRCUT'):
        """
        Solve WCS for all images of a target.
        
        Args:
            date: Observation date (YYYY-MM-DD)
            target_name: Name of target (e.g., 'GK Eri')
            filter_name: Filter used (default 'IRCUT')
        """
        target_dir = self.data_dir / date / 'LIGHT' / target_name
        
        if not target_dir.exists():
            print(f"Target directory does not exist: {target_dir}")
            return
        
        fits_files = sorted(target_dir.glob('*.fits'))
        if not fits_files:
            print(f"No FITS files found in {target_dir}")
            return
        
        print(f"\n{'='*60}")
        print(f"Solving WCS for {target_name} on {date}")
        print(f"{'='*60}")
        
        solved_count = 0
        failed_count = 0
        
        for fits_file in fits_files:
            # Skip files already solved successfully
            if self.conn and not self.dry_run:
                cursor = self.conn.cursor()
                cursor.execute('''
                    SELECT success FROM wcs
                    WHERE date = ? AND target_name = ? AND filter = ? AND filename = ?
                    LIMIT 1
                ''', (date, target_name, filter_name, fits_file.name))
                existing = cursor.fetchone()
                if existing and existing[0] == 1:
                    solved_count += 1
                    continue

            result = self.plate_solve_astap(fits_file)
            
            # Store result in database
            if not self.dry_run:
                cursor = self.conn.cursor()
                cursor.execute('''
                    INSERT OR REPLACE INTO wcs 
                    (date, target_name, filter, filename, success, ra_deg, dec_deg, 
                     solve_time, num_stars, faintest_mag, fov_deg, error_message, timestamp)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                ''', (
                    date, target_name, filter_name, result['filename'],
                    1 if result['success'] else 0,
                    result['ra_deg'], result['dec_deg'],
                    result['solve_time'], result['num_stars'], result['faintest_mag'],
                    result['fov_deg'], result['error_message'],
                    datetime.now().isoformat()
                ))
                self.conn.commit()
            
            if result['success']:
                solved_count += 1
            else:
                failed_count += 1
        
        # Update target table
        if not self.dry_run:
            cursor = self.conn.cursor()
            cursor.execute('''
                UPDATE target 
                SET wcs_solved = ?
                WHERE date = ? AND target_name = ? AND filter = ?
            ''', (solved_count, date, target_name, filter_name))
            self.conn.commit()
        
        print(f"\nWCS solving complete: {solved_count} solved, {failed_count} failed")

    def solve_wcs_for_night(self, date):
        """Solve WCS for every target in an observation night."""
        light_dir = self.data_dir / date / 'LIGHT'

        if not light_dir.exists():
            print(f"LIGHT directory does not exist: {light_dir}")
            return

        target_dirs = sorted(path for path in light_dir.iterdir() if path.is_dir())
        if not target_dirs:
            print(f"No target directories found in {light_dir}")
            return

        print(f"Found {len(target_dirs)} targets for {date}")
        for target_dir in target_dirs:
            fits_files = sorted(target_dir.glob('*.fits'))
            if not fits_files:
                print(f"No FITS files found in {target_dir}")
                continue

            filter_name = self.get_filter_from_fits(fits_files[0]) or 'IRCUT'
            self.solve_wcs_for_target(date, target_dir.name, filter_name)
        
    def get_fov_from_wcs(self, fits_file):
        """
        Extract field of view from WCS solution in FITS file.
        
        Args:
            fits_file: Path to FITS file with WCS solution
            
        Returns:
            FOV in arcminutes (height)
        """
        try:
            with fits.open(fits_file) as hdul:
                wcs = WCS(hdul[0].header)
                if wcs.is_celestial:
                    # Get image dimensions
                    naxis1 = hdul[0].header['NAXIS1']
                    naxis2 = hdul[0].header['NAXIS2']
                    
                    # Calculate FOV
                    center = wcs.pixel_to_world(naxis1/2, naxis2/2)
                    top = wcs.pixel_to_world(naxis1/2, 0)
                    height = center.separation(top).to(u.arcmin).value * 2
                    
                    return height
        except Exception as e:
            print(f"Warning: Could not extract FOV from {fits_file}: {e}")
        return None
    
    def query_vsx(self, target_name):
        """
        Query the AAVSO VSX database for variable star information.
        
        Args:
            target_name: Name of the variable star
            
        Returns:
            Dictionary with VSX information or None if not found
        """
        import xml.etree.ElementTree as ET
        
        base_url = "https://www.aavso.org/vsx/index.php"
        params = {
            'view': 'api.object',
            'ident': target_name
        }
        
        try:
            response = requests.get(base_url, params=params, timeout=10)
            response.raise_for_status()
            
            # Parse XML response (VSX returns XML, not JSON)
            try:
                root = ET.fromstring(response.text)
                
                if root.tag == 'VSXObject':
                    vsx_data = {}
                    for child in root:
                        vsx_data[child.tag] = child.text
                    
                    return {
                        'name': vsx_data.get('Name', target_name),
                        'auid': vsx_data.get('AUID', ''),
                        'ra': vsx_data.get('RA2000', ''),
                        'dec': vsx_data.get('Declination2000', ''),
                        'type': vsx_data.get('VariabilityType', ''),
                        'period': vsx_data.get('Period', ''),
                        'mag_max': vsx_data.get('MaxMag', ''),
                        'mag_min': vsx_data.get('MinMag', '')
                    }
                else:
                    # Unknown XML structure
                    return None
            except ET.ParseError:
                # Not valid XML - might be an error message
                return None
                
        except Exception as e:
            print(f"VSX query failed for {target_name}: {e}")
        
        return None
    
    def query_vsp_photometry(self, target_ra, target_dec, fov_arcmin, target_name=None):
        """
        Query AAVSO VSP (Variable Star Plotter) for comparison stars.
        
        Args:
            target_ra: Target RA in decimal degrees
            target_dec: Target Dec in decimal degrees
            fov_arcmin: Field of view in arcminutes
            target_name: Optional target name
            
        Returns:
            Dictionary with comparison stars or None
        """
        base_url = "https://apps.aavso.org/vsp/api/chart/"
        
        # Preserve the caller-provided FOV in arcminutes. The VSP endpoint
        # expects the chart field size in arcminutes, and this pipeline already
        # tracks the FOV in arcminutes from its metadata.
        fov_value = fov_arcmin if fov_arcmin is not None else 1.0

        params = {
            'fov': fov_value,
            'maglimit': 14.5
        }

        if target_name:
            params['star'] = target_name
        else:
            params['ra'] = target_ra
            params['dec'] = target_dec
        
        try:
            headers = {
                'Accept': 'application/json',
                'User-Agent': 'SeestarPipeline/1.0'
            }
            response = requests.get(base_url, params=params, headers=headers, timeout=60)
            response.raise_for_status()
            text = response.text
            try:
                data = response.json()
            except Exception as je:
                print("[DEBUG] VSP JSON parse failed")
                print(f"[DEBUG] URL: {response.url}")
                print(f"[DEBUG] Status: {response.status_code}")
                snippet = text
                if len(snippet) > 400:
                    snippet = snippet[:400] + '...'
                print(f"[DEBUG] Body: {snippet}")
                print(f"[DEBUG] JSON error: {je}")
                return None

            if isinstance(data, dict) and 'photometry' in data:
                return {
                    'chart_id': data.get('chartid', ''),
                    'auid': data.get('auid', ''),
                    'comp_stars': data.get('photometry', [])
                }

            # Debug when photometry missing
            debug_keys = list(data.keys()) if isinstance(data, dict) else type(data)
            print("[DEBUG] VSP response missing 'photometry'")
            print(f"[DEBUG] URL: {response.url}")
            print(f"[DEBUG] Status: {response.status_code}")
            print(f"[DEBUG] Keys: {debug_keys}")
            snippet = str(data)
            if len(snippet) > 400:
                snippet = snippet[:400] + '...'
            print(f"[DEBUG] Body: {snippet}")
        except Exception as e:
            print(f"VSP query failed: {e}")
        
        return None
    
    def calculate_time_and_airmass(self, fits_file, target_ra, target_dec, observatory_location=None):
        """
        Calculate observation time (JD, HJD) and airmass from FITS header.
        
        Args:
            fits_file: Path to FITS file
            target_ra: Target RA in degrees
            target_dec: Target Dec in degrees
            observatory_location: EarthLocation object (if None, will try to get from FITS)
            
        Returns:
            Dictionary with JD, HJD, and airmass
        """
        try:
            with fits.open(fits_file) as hdul:
                header = hdul[0].header
                
                # Get observation time from header (matching pipeline.py)
                if 'DATE-OBS' in header:
                    obs_time_str = header['DATE-OBS']
                    # Handle various formats
                    if 'T' not in obs_time_str and 'TIME-OBS' in header:
                        obs_time_str = obs_time_str + 'T' + header['TIME-OBS']
                    obs_time = Time(obs_time_str, format='isot', scale='utc')
                elif 'JD' in header:
                    obs_time = Time(header['JD'], format='jd')
                else:
                    print(f"Warning: No time information in {fits_file}")
                    return None
                
                # Get or estimate observatory location (matching pipeline.py)
                if observatory_location is None:
                    # Try to get from header
                    if all(k in header for k in ['SITELAT', 'SITELONG', 'SITEELEV']):
                        observatory_location = EarthLocation(
                            lat=header['SITELAT'] * u.deg,
                            lon=header['SITELONG'] * u.deg,
                            height=header['SITEELEV'] * u.m
                        )
                    else:
                        # Use default location matching pipeline.py (Greenwich)
                        print(f"Warning: No site coordinates in header, using default")
                        observatory_location = EarthLocation(lat=51.4778*u.deg, lon=0*u.deg, height=0*u.m)
                
                
                # Calculate JD and HJD (matching pipeline.py)
                jd = obs_time.jd
                
                # Heliocentric correction
                target_coord = SkyCoord(ra=target_ra*u.deg, dec=target_dec*u.deg, frame='icrs')
                ltt_helio = obs_time.light_travel_time(target_coord, kind='heliocentric', location=observatory_location)
                hjd = (obs_time + ltt_helio).jd
                
                # Calculate airmass
                altaz_frame = AltAz(obstime=obs_time, location=observatory_location)
                target_altaz = target_coord.transform_to(altaz_frame)
                
                # Airmass using simple sec(z) approximation (matching pipeline.py)
                zenith_angle = 90 - target_altaz.alt.deg
                if zenith_angle < 90:
                    airmass = 1.0 / np.cos(np.radians(zenith_angle))
                else:
                    airmass = 99.0  # Below horizon
                
                return {
                    'jd': jd,
                    'hjd': hjd,
                    'airmass': airmass
                }
        except Exception as e:
            print(f"Error calculating time/airmass for {fits_file}: {e}")
            return None
    
    def perform_aperture_photometry(self, fits_files, stars_dict, vsx_info, aperture_params, 
                                   filter_name='IRCUT', output_file=None):
        """
        Perform aperture photometry on FITS files using comparison stars from VSP.
        
        Args:
            fits_files: List of FITS file paths (with WCS solutions)
            stars_dict: Dictionary with 'variable', 'comp_stars', 'check_star' entries
            vsx_info: VSX information for the variable
            aperture_params: Dict with 'aperture', 'inner_annulus', 'outer_annulus' in pixels
            filter_name: Filter name
            output_file: Optional output CSV file path
            
        Returns:
            List of photometry results (one dict per file)
        """
        if not PHOTUTILS_AVAILABLE:
            print("Error: photutils is not installed. Cannot perform aperture photometry.")
            print("Install with: pip install photutils")
            return []
        
        results = []
        
        aperture_radius = aperture_params.get('aperture', 10)
        inner_annulus = aperture_params.get('inner_annulus', 15)
        outer_annulus = aperture_params.get('outer_annulus', 25)
        
        print(f"\nPerforming aperture photometry:")
        print(f"  Aperture: {aperture_radius} px")
        print(f"  Sky annulus: {inner_annulus}-{outer_annulus} px")
        
        for fits_file in fits_files:
            try:
                with fits.open(fits_file) as hdul:
                    data = hdul[0].data.astype(float)
                    header = hdul[0].header
                    wcs = WCS(header, relax=True)

                    if not wcs.is_celestial:
                        # Try sidecar WCS files: same dir, Reduced/ with same name, Reduced/ with _g suffix
                        reduced_dir = fits_file.parent / 'Reduced'
                        stem = fits_file.stem
                        orig_stem = stem[:-2] if stem.endswith('_g') else stem
                        light_dir = fits_file.parent if fits_file.parent.name != 'Reduced' else fits_file.parent.parent
                        candidates = [
                            fits_file.with_suffix('.wcs'),
                            reduced_dir / fits_file.with_suffix('.wcs').name,
                            reduced_dir / f"{stem}_g.wcs",
                            light_dir / f"{orig_stem}.wcs"
                        ]
                        wcs_loaded = False
                        for cand in candidates:
                            if cand.exists():
                                try:
                                    from astropy.io.fits import Header
                                    hdr = Header.fromtextfile(str(cand))
                                    wcs = WCS(hdr, relax=True)
                                    if wcs.is_celestial:
                                        wcs_loaded = True
                                        break
                                except Exception:
                                    pass
                        if not wcs_loaded:
                            # As a last resort, attempt to solve WCS for this file now
                            try:
                                solve_result = self.plate_solve_astap(fits_file)
                                if solve_result.get('success'):
                                    sidecar = fits_file.with_suffix('.wcs')
                                    reduced_sidecar = (fits_file.parent / 'Reduced' / fits_file.with_suffix('.wcs').name)
                                    for cand in [sidecar, reduced_sidecar]:
                                        if cand.exists():
                                            try:
                                                with fits.open(cand) as wcs_hdul:
                                                    wcs = WCS(wcs_hdul[0].header)
                                                if wcs.is_celestial:
                                                    wcs_loaded = True
                                                    break
                                            except Exception:
                                                pass
                            except Exception:
                                pass
                            if not wcs_loaded:
                                print(f"Skipping {fits_file.name}: No WCS solution")
                                continue
                    
                    # Get variable star pixel coordinates
                    var_coord = SkyCoord(ra=stars_dict['variable']['ra'] * u.deg,
                                       dec=stars_dict['variable']['dec'] * u.deg)
                    var_x, var_y = wcs.world_to_pixel(var_coord)
                    
                    # Get comparison stars pixel coordinates
                    comp_coords = []
                    comp_mags = []
                    comps_for_zp = stars_dict.get('comp_stars', []) or []
                    check_star = stars_dict.get('check_star')

                    for comp in comps_for_zp:
                        comp_coord = SkyCoord(ra=comp['ra'] * u.deg, dec=comp['dec'] * u.deg)
                        comp_x, comp_y = wcs.world_to_pixel(comp_coord)
                        comp_coords.append((comp_x, comp_y))
                        comp_mags.append(comp.get('mag', 0))

                    check_coord = None
                    if check_star:
                        try:
                            c_coord = SkyCoord(ra=check_star['ra'] * u.deg, dec=check_star['dec'] * u.deg)
                            check_coord = wcs.world_to_pixel(c_coord)
                        except Exception:
                            check_coord = None
                    
                    # Background estimation
                    bkg_estimator = MMMBackground()
                    bkgrms_estimator = MADStdBackgroundRMS()
                    bkg = bkg_estimator(data)
                    bkgrms = bkgrms_estimator(data)
                    
                    # Create apertures
                    positions = [(var_x, var_y)] + comp_coords + ([check_coord] if check_coord else [])
                    apertures = CircularAperture(positions, r=aperture_radius)
                    annulus = CircularAnnulus(positions, r_in=inner_annulus, r_out=outer_annulus)
                    
                    # Perform photometry
                    phot_table = aperture_photometry(data, apertures)
                    bkg_table = aperture_photometry(data, annulus)
                    
                    # Sky-subtracted flux
                    bkg_mean = bkg_table['aperture_sum'] / annulus.area
                    flux = phot_table['aperture_sum'] - bkg_mean * apertures.area
                    
                    # Convert to magnitudes
                    var_flux = flux[0]
                    comp_fluxes = flux[1:1+len(comp_coords)]
                    check_flux = flux[1+len(comp_coords)] if check_coord else None
                    
                    # Calculate instrumental magnitudes
                    if var_flux > 0:
                        var_inst_mag = -2.5 * np.log10(var_flux)
                    else:
                        print(f"Warning: Negative flux for variable in {fits_file.name}")
                        continue
                    
                    # Calculate ensemble comparison magnitude
                    comp_inst_mags = []
                    comp_cat_mags = []
                    for i, (cflux, cmag) in enumerate(zip(comp_fluxes, comp_mags)):
                        if cflux > 0:
                            comp_inst_mags.append(-2.5 * np.log10(cflux))
                            comp_cat_mags.append(cmag)
                    
                    if len(comp_inst_mags) == 0:
                        print(f"Warning: No valid comp stars in {fits_file.name}")
                        continue
                    
                    # Calculate zero point from comparison stars
                    zero_points = np.array(comp_cat_mags) - np.array(comp_inst_mags)
                    zero_point = np.median(zero_points)
                    
                    # Calibrated variable magnitude
                    var_mag = var_inst_mag + zero_point
                    var_error = 0.01  # Placeholder; should calculate from SNR

                    # Check star magnitude (optional)
                    check_mag = None
                    check_error = None
                    check_label = None
                    if check_flux is not None and check_flux > 0:
                        check_inst_mag = -2.5 * np.log10(check_flux)
                        check_mag = check_inst_mag + zero_point
                        check_error = 0.01
                        check_label = check_star.get('label') if check_star else None
                    
                    # Get time and airmass
                    time_info = self.calculate_time_and_airmass(
                        fits_file,
                        stars_dict['variable']['ra'],
                        stars_dict['variable']['dec']
                    )
                    
                    if time_info:
                        result = {
                            'filename': fits_file.name,
                            'jd': time_info['jd'],
                            'hjd': time_info['hjd'],
                            'airmass': time_info['airmass'],
                            'variable_mag': var_mag,
                            'variable_error': var_error,
                            'check_mag': check_mag,
                            'check_error': check_error,
                            'check_label': check_label,
                            'comp_mag': np.mean(comp_cat_mags),
                            'num_comp_stars': len(comp_inst_mags),
                            'zero_point': zero_point
                        }
                        
                        results.append(result)
                        print(f"  {fits_file.name}: V={var_mag:.3f} ± {var_error:.3f}, ZP={zero_point:.3f}")
            
            except Exception as e:
                print(f"Error processing {fits_file}: {e}")
                continue
        
        # Save results if output file specified
        if output_file and results:
            import csv
            with open(output_file, 'w', newline='') as f:
                writer = csv.DictWriter(f, fieldnames=results[0].keys())
                writer.writeheader()
                writer.writerows(results)
            print(f"\nPhotometry results saved to {output_file}")
        
        return results

    def generate_aavso_aid_report(self, photometry_csv, target_name, obscode='KSCA', chart_id='', variable_auid='', filter_name='V', date_type='HJD'):
        """Generate AAVSO AID (Extended) format report from photometry CSV.

        photometry_csv: path to CSV produced by perform_aperture_photometry
        target_name: variable star name
        obscode: AAVSO observer code
        chart_id: VSP chart id
        variable_auid: AAVSO UID for the variable
        filter_name: photometric filter (default V)
        date_type: 'HJD' or 'JD' (default HJD)
        """
        import csv
        from datetime import datetime

        phot_path = Path(photometry_csv)
        if not phot_path.exists():
            print(f"[WARN] Photometry file not found: {photometry_csv}")
            return None

        # Choose date column
        date_col = 'hjd' if date_type.lower() == 'hjd' else 'jd'

        rows = []
        with open(phot_path, 'r', newline='') as f:
            reader = csv.DictReader(f)
            for row in reader:
                try:
                    date_val = float(row.get(date_col, 0))
                    mag = float(row.get('variable_mag'))
                    merr = float(row.get('variable_error')) if row.get('variable_error') else 0.01
                    airmass = float(row.get('airmass', 0))
                    check_mag = row.get('check_mag')
                    check_label = row.get('check_label') or ''
                    check_mag_val = float(check_mag) if check_mag not in (None, '', 'None') else ''
                    num_comp = int(row.get('num_comp_stars', 0))
                    comp_mag = float(row.get('comp_mag', 0)) if row.get('comp_mag') else 0
                    rows.append({
                        'date': date_val,
                        'mag': mag,
                        'merr': merr,
                        'airmass': airmass,
                        'check_mag': check_mag_val,
                        'check_label': check_label,
                        'num_comp': num_comp,
                        'comp_mag': comp_mag
                    })
                except Exception:
                    continue

        if not rows:
            print(f"[WARN] No rows parsed for AAVSO report from {photometry_csv}")
            return None

        star_identifier = variable_auid if variable_auid else target_name

        outfile = phot_path.with_name(f"AAVSO_AID_Report_{phot_path.stem}.txt")
        with open(outfile, 'w', newline='') as out:
            # Header
            out.write("#TYPE=Extended\n")
            out.write(f"#OBSCODE={obscode}\n")
            out.write("#SOFTWARE=SeeStar Pipeline\n")
            out.write("#DELIM=,\n")
            out.write(f"#DATE={date_type.upper()}\n")
            out.write("#OBSTYPE=CCD\n")
            out.write("#NAME,DATE,MAG,MERR,FILT,TRANS,MTYPE,CNAME,CMAG,KNAME,KMAG,AMASS,GROUP,CHART,NOTES\n")

            for r in rows:
                # Determine CNAME and CMAG based on number of comp stars
                if r['num_comp'] == 1:
                    cname = 'COMP'  # We don't track individual comp UIDs in CSV
                    cmag = f"{r['comp_mag']:.3f}"
                else:
                    cname = 'ENSEMBLE'
                    cmag = 'na'
                
                kname = r['check_label'] if r['check_label'] else 'na'
                kmag = f"{r['check_mag']:.3f}" if isinstance(r['check_mag'], float) else 'na'
                amass = f"{r['airmass']:.3f}"
                
                out.write(f"{star_identifier},{r['date']:.5f},{r['mag']:.3f},{r['merr']:.3f},TG,NO,na,{cname},{cmag},{kname},{kmag},{amass},1,{chart_id},na\n")

        print(f"[OK] AAVSO AID report written: {outfile}")
        return outfile
    
    def close(self):
        """Close database connection."""
        if self.conn:
            self.conn.close()


def main():
    """Example usage of the Seestar pipeline."""
    import argparse
    
    parser = argparse.ArgumentParser(description='Seestar S50 Photometry Pipeline')
    parser.add_argument('--data-dir', default='./data/Seestar', help='Seestar data directory')
    parser.add_argument('--db', default='seestar_pipeline.db', help='Database path')
    parser.add_argument('--scan', action='store_true', help='Scan all nights')
    parser.add_argument('--solve-wcs', nargs='+', metavar='VALUE',
                       help='Solve WCS for DATE, or for DATE TARGET FILTER')
    parser.add_argument('--dry-run', action='store_true', help='Dry run mode')
    
    args = parser.parse_args()
    
    # Initialize pipeline
    pipeline = SeestarPipeline(
        data_dir=args.data_dir,
        db_path=args.db,
        dry_run=args.dry_run
    )
    
    pipeline.setup_database()
    
    if args.scan:
        pipeline.scan_all_nights()
    
    if args.solve_wcs:
        if len(args.solve_wcs) == 1:
            pipeline.solve_wcs_for_night(args.solve_wcs[0])
        elif len(args.solve_wcs) == 3:
            date, target, filter_name = args.solve_wcs
            pipeline.solve_wcs_for_target(date, target, filter_name)
        else:
            parser.error('--solve-wcs requires DATE or DATE TARGET FILTER')
    
    pipeline.close()


if __name__ == '__main__':
    main()
