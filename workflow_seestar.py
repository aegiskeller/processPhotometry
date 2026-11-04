#!/usr/bin/env python3
"""
Quick workflow script for Seestar pipeline - process a single target from start to finish.
"""

from pathlib import Path
import argparse
import re
import sys

import astropy.units as u
from astropy.coordinates import SkyCoord

from seestar_pipeline import SeestarPipeline


def _parse_target_coords(vsx_info, fallback_ra=None, fallback_dec=None):
    """Return target RA/Dec in degrees from VSX info or fallbacks.

    Logic:
    - If VSX RA looks sexagesimal (contains ':' or spaces), treat as hourangle.
    - If VSX RA is numeric:
        * If value <= 24, interpret as hours.
        * Else interpret as degrees.
    - Falls back to provided RA/Dec if VSX parse fails.
    """
    ra_deg = dec_deg = None

    if vsx_info and vsx_info.get('ra') and vsx_info.get('dec'):
        ra_raw = vsx_info['ra']
        dec_raw = vsx_info['dec']

        # Determine RA unit heuristic
        def _parse_ra_dec(ra_val, dec_val, ra_unit):
            c = SkyCoord(ra_val, dec_val, unit=(ra_unit, u.deg))
            return c.ra.deg, c.dec.deg

        try:
            # If RA string has separators, assume sexagesimal hourangle
            if isinstance(ra_raw, str) and (':' in ra_raw or ' ' in ra_raw):
                ra_deg, dec_deg = _parse_ra_dec(ra_raw, dec_raw, u.hourangle)
            else:
                ra_num = float(ra_raw)
                dec_num = float(dec_raw)
                if ra_num <= 24:
                    ra_deg, dec_deg = _parse_ra_dec(ra_num, dec_num, u.hourangle)
                else:
                    ra_deg, dec_deg = _parse_ra_dec(ra_num, dec_num, u.deg)
        except Exception:
            try:
                ra_deg, dec_deg = _parse_ra_dec(float(ra_raw), float(dec_raw), u.deg)
            except Exception:
                ra_deg = dec_deg = None

    if ra_deg is None or dec_deg is None:
        ra_deg = fallback_ra
        dec_deg = fallback_dec

    return ra_deg, dec_deg

def process_target_workflow(date, target_name, filter_name='IRCUT', solve_wcs=True,
                            data_dir='D:/Seestar'):
    """
    Complete workflow for processing Seestar LIGHT frames.
    Collects all LIGHT frames from the date and processes them as the target.
    """
    print("="*70)
    print(f"SEESTAR PROCESSING WORKFLOW: {target_name} ({date})")
    print("="*70)
    
    # Initialize pipeline
    pipeline = SeestarPipeline(
        data_dir=data_dir,
        db_path='seestar_pipeline.db'
    )
    
    pipeline.setup_database()
    
    # Step 1: Find all LIGHT frames from this date
    print("\n[1/6] Checking for LIGHT frames...")
    light_dir = Path(data_dir) / date / 'LIGHT' / target_name
    
    if not light_dir.exists():
        print(f"[ERROR] LIGHT directory does not exist: {light_dir}")
        pipeline.close()
        return False
    
    # Collect all FITS files from this directory
    fits_files = sorted(light_dir.glob('*.fits'))
    num_images = len(fits_files)
    
    if num_images == 0:
        print(f"[ERROR] No FITS files found in {light_dir}")
        pipeline.close()
        return False
    
    print(f"[OK] Found {num_images} FITS files")
    
    # Step 2: Update database
    print("\n[2/6] Updating database...")
    cursor = pipeline.conn.cursor()
    cursor.execute('''
        INSERT OR REPLACE INTO target (date, target_name, filter, num_images)
        VALUES (?, ?, ?, ?)
    ''', (date, target_name, filter_name, num_images))
    pipeline.conn.commit()
    print(f"[OK] Database updated: {date}/{target_name}/{filter_name}")
    
    # Step 3: Query VSX
    print("\n[3/6] Querying VSX for variable star information...")
    vsx_info = pipeline.query_vsx(target_name)
    
    if vsx_info:
        print(f"[OK] Found in VSX:")
        print(f"  Name: {vsx_info['name']}")
        print(f"  AUID: {vsx_info['auid']}")
        print(f"  Type: {vsx_info['type']}")
        print(f"  RA/Dec: {vsx_info['ra']}, {vsx_info['dec']}")
        print(f"  Mag Range: {vsx_info['mag_max']} - {vsx_info['mag_min']}")
        
        # Update database with AUID
        cursor.execute('''
            UPDATE target 
            SET variable_auid = ?
            WHERE date = ? AND target_name = ? AND filter = ?
        ''', (vsx_info['auid'], date, target_name, filter_name))
        pipeline.conn.commit()
    else:
        print(f"[WARN] Not found in VSX (may be a standard field)")
    
    # Step 4: WCS Solving (skips if already complete)
    cursor.execute('''
        SELECT COUNT(*) FROM wcs 
        WHERE date = ? AND target_name = ? AND filter = ? AND success = 1
    ''', (date, target_name, filter_name))
    existing_solved = cursor.fetchone()[0]

    if solve_wcs and existing_solved < num_images:
        print(f"\n[4/6] Solving WCS for {num_images} images (currently {existing_solved} solved)...")
        print("[INFO] This may take several minutes...")
        pipeline.solve_wcs_for_target(date, target_name, filter_name)
        cursor.execute('''
            SELECT COUNT(*) FROM wcs 
            WHERE date = ? AND target_name = ? AND filter = ? AND success = 1
        ''', (date, target_name, filter_name))
        solved_count = cursor.fetchone()[0]
        print(f"[OK] WCS solving complete: {solved_count}/{num_images} solved")
    else:
        solved_count = existing_solved
        cursor.execute('''
            UPDATE target SET wcs_solved = ?
            WHERE date = ? AND target_name = ? AND filter = ?
        ''', (solved_count, date, target_name, filter_name))
        pipeline.conn.commit()
        print(f"\n[4/6] Skipping WCS solving (already {solved_count}/{num_images} solved)")

    # Step 5: Aperture photometry
    print("\n[5/6] Running aperture photometry on solved images...")

    photometry_count = 0
    solved_files = []
    reduced_dir = light_dir / 'Reduced'
    for row in cursor.execute('''
        SELECT filename FROM wcs
        WHERE date = ? AND target_name = ? AND filter = ? AND success = 1
    ''', (date, target_name, filter_name)).fetchall():
        fname = row[0]
        reduced_g = reduced_dir / f"{Path(fname).stem}_g.fits"
        reduced_orig = reduced_dir / fname
        if reduced_g.exists():
            solved_files.append(reduced_g)
        elif reduced_orig.exists():
            solved_files.append(reduced_orig)
        else:
            solved_files.append(light_dir / fname)

    if not solved_files:
        print("[WARN] No solved images available; skipping photometry")
    else:
        # Determine target coordinates
        fallback_ra = fallback_dec = None
        cursor.execute('''
            SELECT ra_deg, dec_deg FROM wcs
            WHERE date = ? AND target_name = ? AND filter = ? AND success = 1
            LIMIT 1
        ''', (date, target_name, filter_name))
        first_wcs_row = cursor.fetchone()
        if first_wcs_row:
            fallback_ra, fallback_dec = first_wcs_row

        target_ra_deg, target_dec_deg = _parse_target_coords(vsx_info, fallback_ra, fallback_dec)

        if target_ra_deg is None or target_dec_deg is None:
            print("[WARN] Could not determine target coordinates; skipping photometry")
        else:
            fov_arcmin = pipeline.fov_height or 76.2
            print(f"[INFO] Querying VSP for comp stars: RA={target_ra_deg:.6f} Dec={target_dec_deg:.6f} FOV={fov_arcmin:.1f} arcmin")
            vsp_target_name = vsx_info.get('name') or target_name
            vsp = pipeline.query_vsp_photometry(target_ra_deg, target_dec_deg, fov_arcmin, vsp_target_name)

            if not vsp or not vsp.get('comp_stars'):
                print("[WARN] No comparison stars returned from VSP; skipping photometry")
            else:
                raw_comp = vsp.get('comp_stars', [])
                print(f"[INFO] VSP returned {len(raw_comp)} comparison stars (chart {vsp.get('chart_id','')})")
                if raw_comp:
                    sample = raw_comp[:3]
                    print("[DEBUG] Sample comp star entries:")
                    for s in sample:
                        print(f"        {s}")

                def _parse_star_coords(star):
                    ra_val = star.get('ra')
                    dec_val = star.get('dec')
                    if ra_val is None or dec_val is None:
                        return None
                    # Try float first
                    try:
                        return float(ra_val), float(dec_val)
                    except Exception:
                        pass
                    # Try sexagesimal parsing
                    try:
                        coord = SkyCoord(str(ra_val), str(dec_val), unit=(u.hourangle, u.deg))
                        return coord.ra.deg, coord.dec.deg
                    except Exception:
                        try:
                            coord = SkyCoord(str(ra_val), str(dec_val), unit=(u.deg, u.deg))
                            return coord.ra.deg, coord.dec.deg
                        except Exception:
                            return None

                mag_keys = ['V', 'v', 'mag', 'Mag', 'Vmag', 'vmag', 'mag1', 'MAG', 'magnitude']
                comp_stars = []
                skipped_no_mag = skipped_no_coord = 0

                def _pick_band_mag(star):
                    # Prefer explicit bands array with V mag
                    bands = star.get('bands') if isinstance(star, dict) else None
                    if isinstance(bands, list):
                        v_candidates = [b for b in bands if str(b.get('band','')).upper() == 'V' and b.get('mag') is not None]
                        if v_candidates:
                            return v_candidates[0].get('mag'), 'V'
                        # fallback: first band if V not present
                        if bands and bands[0].get('mag') is not None:
                            return bands[0].get('mag'), bands[0].get('band')
                    # Fallback to top-level mag fields
                    band_val = star.get('band') or star.get('Band') if isinstance(star, dict) else None
                    for mk in mag_keys:
                        if isinstance(star, dict) and mk in star and star.get(mk) not in (None, ''):
                            return star.get(mk), band_val
                    if isinstance(star, dict) and 'mag' in star and star.get('mag') not in (None, ''):
                        return star.get('mag'), band_val
                    return None, band_val

                for star in raw_comp:
                    coords = _parse_star_coords(star)
                    if not coords:
                        skipped_no_coord += 1
                        continue

                    mag_val, band_val = _pick_band_mag(star)
                    if mag_val is None:
                        skipped_no_mag += 1
                        continue
                    try:
                        mag_val = float(mag_val)
                    except Exception:
                        skipped_no_mag += 1
                        continue
                    comp_stars.append({
                        'ra': coords[0],
                        'dec': coords[1],
                        'mag': mag_val,
                        'band': band_val,
                        'label': star.get('label')
                    })

                if comp_stars:
                    print(f"[INFO] Parsed {len(comp_stars)} comp stars; skipped {skipped_no_coord} (coord) / {skipped_no_mag} (mag)")
                else:
                    print(f"[WARN] No usable comp stars parsed; skipped {skipped_no_coord} (coord) / {skipped_no_mag} (mag)")

                if not comp_stars:
                    print("[WARN] No usable comparison stars; skipping photometry")
                else:
                    # Choose a check star: brightest comp, rest for zero-point
                    comp_stars_sorted = sorted(comp_stars, key=lambda s: s['mag'])
                    check_star = comp_stars_sorted[0] if len(comp_stars_sorted) >= 1 else None
                    comps_for_zp = comp_stars_sorted[1:] if len(comp_stars_sorted) >= 2 else comp_stars_sorted

                    stars_dict = {
                        'variable': {'ra': target_ra_deg, 'dec': target_dec_deg, 'name': target_name},
                        'comp_stars': comps_for_zp,
                        'check_star': check_star
                    }

                    aperture_params = {
                        'aperture': 10,
                        'inner_annulus': 15,
                        'outer_annulus': 25
                    }

                    output_dir = light_dir / 'Reduced'
                    output_dir.mkdir(exist_ok=True)
                    output_file = output_dir / f"{target_name.replace(' ', '_')}_{date}_photometry.csv"

                    results = pipeline.perform_aperture_photometry(
                        solved_files,
                        stars_dict,
                        vsx_info,
                        aperture_params,
                        filter_name=filter_name,
                        output_file=output_file
                    )

                    if results:
                        photometry_count = len(results)
                        cursor.executemany('''
                            INSERT OR REPLACE INTO photometry (
                                date, target_name, filter, filename, jd, hjd, airmass,
                                variable_mag, variable_error, check_mag, check_error,
                                comp_mag, num_comp_stars, zero_point
                            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                        ''', [
                            (
                                date, target_name, filter_name, r.get('filename'), r.get('jd'), r.get('hjd'), r.get('airmass'),
                                r.get('variable_mag'), r.get('variable_error'), r.get('check_mag'), r.get('check_error'),
                                r.get('comp_mag'), r.get('num_comp_stars'), r.get('zero_point')
                            ) for r in results
                        ])
                        cursor.execute('''
                            UPDATE target SET apphot = ?
                            WHERE date = ? AND target_name = ? AND filter = ?
                        ''', (photometry_count, date, target_name, filter_name))
                        pipeline.conn.commit()

                        # Generate AAVSO AID report
                        aid_file = pipeline.generate_aavso_aid_report(
                            output_file,
                            target_name=target_name,
                            obscode='KSCA',
                            chart_id=vsp.get('chart_id','') if vsp else '',
                            variable_auid=vsx_info.get('auid') if vsx_info else '',
                            filter_name='V',
                            date_type='HJD'
                        )
                        if aid_file:
                            print(f"[OK] AAVSO AID report: {aid_file}")
                    else:
                        print("[WARN] Photometry produced no results")

    # Step 6: Summary
    print("\n[6/6] Processing summary:")
    print("-" * 70)
    
    cursor.execute('''
        SELECT num_images, wcs_solved, apphot, variable_auid
        FROM target
        WHERE date = ? AND target_name = ? AND filter = ?
    ''', (date, target_name, filter_name))
    
    row = cursor.fetchone()
    if row:
        print(f"  Images:      {row[0]}")
        print(f"  WCS Solved:  {row[1]}")
        print(f"  Photometry:  {row[2]}")
        print(f"  Variable AUID: {row[3] or 'N/A'}")
    
    print("-" * 70)
    print("[OK] Processing complete!")
    
    # Cleanup
    pipeline.close()
    return True


def process_night_workflow(date, solve_wcs=True, data_dir='D:/Seestar'):
    """Process every target directory for an observation night."""
    light_dir = Path(data_dir) / date / 'LIGHT'
    if not light_dir.exists():
        print(f"[ERROR] LIGHT directory does not exist: {light_dir}")
        return False

    target_dirs = sorted(path for path in light_dir.iterdir() if path.is_dir())
    if not target_dirs:
        print(f"[ERROR] No target directories found in {light_dir}")
        return False

    print(f"Found {len(target_dirs)} targets for {date}")
    filter_detector = SeestarPipeline(data_dir=data_dir)
    all_succeeded = True
    for target_dir in target_dirs:
        fits_files = sorted(target_dir.glob('*.fits'))
        if not fits_files:
            print(f"[WARN] No FITS files found in {target_dir}; skipping")
            continue

        filter_name = filter_detector.get_filter_from_fits(fits_files[0]) or 'IRCUT'
        succeeded = process_target_workflow(
            date,
            target_dir.name,
            filter_name,
            solve_wcs=solve_wcs,
            data_dir=data_dir
        )
        all_succeeded = succeeded and all_succeeded

    filter_detector.close()
    return all_succeeded


def process_all_nights_workflow(solve_wcs=True, data_dir='D:/Seestar'):
    """Process every observation night beneath the data directory."""
    data_path = Path(data_dir)
    if not data_path.exists():
        print(f"[ERROR] Data directory does not exist: {data_path}")
        return False

    night_dirs = sorted(
        path for path in data_path.iterdir()
        if path.is_dir()
        and re.fullmatch(r'\d{4}-\d{2}-\d{2}', path.name)
        and (path / 'LIGHT').is_dir()
    )
    if not night_dirs:
        print(f"[ERROR] No observation nights found in {data_path}")
        return False

    print(f"Found {len(night_dirs)} observation nights in {data_path}")
    all_succeeded = True
    for night_dir in night_dirs:
        succeeded = process_night_workflow(
            night_dir.name,
            solve_wcs=solve_wcs,
            data_dir=data_dir
        )
        all_succeeded = succeeded and all_succeeded

    return all_succeeded


def main():
    """Command-line interface for workflow."""
    parser = argparse.ArgumentParser(
        description='Process Seestar targets from one night or the entire data directory'
    )
    parser.add_argument('date', nargs='?', help='Observation date (YYYY-MM-DD)')
    parser.add_argument('target_name', nargs='?', help='Target directory name (default: all targets)')
    parser.add_argument('filter', nargs='?', default='IRCUT', help='Filter name (default: IRCUT)')
    parser.add_argument('--data-dir', default='D:/Seestar', help='Root Seestar data directory')
    parser.add_argument('--no-solve', action='store_true', help='Reuse existing WCS solutions')
    parser.add_argument('--all', action='store_true', help='Process every observation night in the data directory')
    args = parser.parse_args()

    if args.all:
        if args.date or args.target_name:
            parser.error('--all cannot be combined with a date or target name')
        success = process_all_nights_workflow(
            solve_wcs=not args.no_solve,
            data_dir=args.data_dir
        )
    elif not args.date:
        parser.error('date is required unless --all is specified')
    elif args.target_name:
        success = process_target_workflow(
            args.date,
            args.target_name,
            args.filter,
            solve_wcs=not args.no_solve,
            data_dir=args.data_dir
        )
    else:
        success = process_night_workflow(
            args.date,
            solve_wcs=not args.no_solve,
            data_dir=args.data_dir
        )
    sys.exit(0 if success else 1)


if __name__ == '__main__':
    main()
