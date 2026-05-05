#!/usr/bin/env python3
"""
Find targets with apphot='nocomps' and query VSX with their mean coordinates.
This can help identify targets that weren't found in VSX by name but exist at those coordinates.
"""

import sqlite3
import requests
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse_single_table
import astropy.units as u
from io import BytesIO
import sys
import io
import time

# Set UTF-8 encoding for stdout when redirecting output
if sys.stdout.encoding != 'utf-8':
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

# Minimal polite delay between VSX requests (seconds)
VSX_DELAY_SECONDS = 5.0

def query_vsx_by_name(target_name):
    """
    Query AAVSO VSX for target information using the JSON API (name-based search).
    This is more reliable than the coordinate search which has server-side errors.
    
    Args:
        target_name: Name of the variable star
        
    Returns:
        Dictionary with target info, or None if not found
    """
    try:
        # VSX JSON API endpoint (same as used in pipeline.py)
        url = "https://www.aavso.org/vsx/index.php"
        params = {
            'view': 'api.object',
            'format': 'json',
            'ident': target_name
        }
        
        response = requests.get(url, params=params, timeout=30)
        
        if response.status_code == 200:
            data = response.json()
            
            if 'VSXObject' in data and data['VSXObject']:
                obj = data['VSXObject']
                
                # Parse RA/Dec
                ra_str = obj.get('RA2000')
                dec_str = obj.get('Declination2000')
                
                if ra_str and dec_str:
                    try:
                        ra_deg = float(ra_str)
                        dec_deg = float(dec_str)
                    except (ValueError, TypeError):
                        return {'name': obj.get('Name'), 'error': 'bad_coords'}
                    
                    return {
                        'name': obj.get('Name'),
                        'auid': obj.get('AUID'),
                        'ra_deg': ra_deg,
                        'dec_deg': dec_deg,
                        'var_type': obj.get('Type'),
                        'period': obj.get('Period'),
                        'mag_max_str': obj.get('MaxMag', ''),
                        'mag_min_str': obj.get('MinMag', ''),
                        'epoch': obj.get('Epoch')
                    }
        
        return None
        
    except Exception as e:
        print(f"    Error querying VSX: {e}")
        return None


def query_vsx_by_coords(ra_deg, dec_deg, radius_arcmin=2.0):
    """
    Query AAVSO VSX for variable stars near the given coordinates.
    
    Args:
        ra_deg: Right Ascension in decimal degrees
        dec_deg: Declination in decimal degrees
        radius_arcmin: Search radius in arcminutes (default 2.0)
        
    Returns:
        Dictionary with closest target info, or None if not found
    """
    try:
        # VSX coordinate search using VOTable format
        # Convert to sexagesimal format for better compatibility
        coord = SkyCoord(ra=ra_deg*u.deg, dec=dec_deg*u.deg, frame='icrs')
        ra_sex = coord.ra.to_string(unit=u.hourangle, sep=':', precision=2)
        dec_sex = coord.dec.to_string(unit=u.deg, sep=':', precision=1)
        
        url = "https://www.aavso.org/vsx/index.php"
        params = {
            'view': 'query.votable',
            'coords': f"{ra_sex} {dec_sex}",
            'format': 's',  # sexagesimal
            'size': str(radius_arcmin),
            'unit': '3'  # arcminutes
        }
        
        response = requests.get(url, params=params, timeout=30)
        
        if response.status_code != 200:
            print(f"    VSX coordinate query failed with status {response.status_code}")
            return None
        
        # Parse VOTable response
        table = parse_single_table(BytesIO(response.content))
        
        if table is None or len(table.array) == 0:
            return None
        
        # Get the first (closest) result
        row = table.array[0]
        
        def _val(key):
            val = row[key]
            try:
                if getattr(val, "mask", False):
                    return None
                return val.item() if hasattr(val, 'item') else val
            except Exception:
                return val
        
        name = _val("Name")
        if isinstance(name, bytes):
            name = name.decode(errors="ignore")
        
        var_type = _val("Type")
        if isinstance(var_type, bytes):
            var_type = var_type.decode(errors="ignore")
        
        # Parse coordinates
        ra_str = _val("RAJ2000")
        dec_str = _val("DEJ2000")
        
        # Convert sexagesimal to degrees if needed
        try:
            if isinstance(ra_str, (bytes, str)):
                if isinstance(ra_str, bytes):
                    ra_str = ra_str.decode()
                coord = SkyCoord(ra_str, dec_str, unit=(u.hourangle, u.deg))
                vsx_ra = coord.ra.deg
                vsx_dec = coord.dec.deg
            else:
                vsx_ra = float(ra_str) if ra_str is not None else None
                vsx_dec = float(dec_str) if dec_str is not None else None
        except Exception:
            vsx_ra = None
            vsx_dec = None
        
        return {
            'name': name,
            'auid': _val("AUID"),
            'ra_deg': vsx_ra,
            'dec_deg': vsx_dec,
            'var_type': var_type,
            'period': _val("Period"),
            'mag_max_str': _val("max") or '',
            'mag_min_str': _val("min") or '',
            'epoch': _val("Epoch")
        }
        
    except Exception as e:
        print(f"    Error querying VSX by coordinates: {e}")
        return None


def query_simbad_by_coords(ra_deg, dec_deg, radius_arcmin=2.0):
    """Cone search SIMBAD via TAP; returns closest match dict or None."""
    try:
        radius_deg = float(radius_arcmin) / 60.0
        adql = f"""
        SELECT TOP 1
            main_id,
            ra,
            dec,
            otype,
            flux_V,
            DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra_deg}, {dec_deg})) AS dist
        FROM basic
        WHERE 1 = CONTAINS(
            POINT('ICRS', ra, dec),
            CIRCLE('ICRS', {ra_deg}, {dec_deg}, {radius_deg})
        )
        ORDER BY dist
        """
        url = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
        params = {
            "request": "doQuery",
            "lang": "adql",
            "format": "votable",
            "query": adql
        }
        response = requests.get(url, params=params, timeout=30)
        if response.status_code != 200:
            print(f"    SIMBAD query failed with status {response.status_code}")
            return None
        table = parse_single_table(BytesIO(response.content))
        if table is None or len(table.array) == 0:
            return None

        row = table.array[0]

        def _val(key):
            val = row[key]
            try:
                if getattr(val, "mask", False):
                    return None
                return val.item()
            except Exception:
                return val

        main_id = _val("main_id")
        if isinstance(main_id, bytes):
            main_id = main_id.decode(errors="ignore")

        otype = _val("otype")
        if isinstance(otype, bytes):
            otype = otype.decode(errors="ignore")

        return {
            "name": main_id,
            "ra_deg": _val("ra"),
            "dec_deg": _val("dec"),
            "otype": otype,
            "vmag": _val("flux_V"),
            "dist_deg": _val("dist"),
        }
    except Exception as e:
        print(f"    SIMBAD error: {e}")
        return None

def calculate_separation(ra1, dec1, ra2, dec2):
    """Calculate angular separation in arcseconds."""
    try:
        coord1 = SkyCoord(ra=ra1*u.deg, dec=dec1*u.deg, frame='icrs')
        coord2 = SkyCoord(ra=ra2*u.deg, dec=dec2*u.deg, frame='icrs')
        return coord1.separation(coord2).arcsec
    except:
        return float('inf')

def main():
    # Connect to database
    conn = sqlite3.connect('wombatpipeline.db')
    cursor = conn.cursor()
    
    # Find all targets with apphot='nocomps' that start with V, G, or match pattern 'XX YYY'
    # Exclude IC and NGC objects
    cursor.execute('''
        SELECT DISTINCT date, target_name, filter
        FROM target
        WHERE apphot = 'nocomps'
          AND filter = 'V'
          AND target_name NOT LIKE 'IC %'
          AND target_name NOT LIKE 'NGC %'
          AND (
              target_name LIKE 'V%'
              OR target_name LIKE 'G%'
              OR target_name GLOB '?? *'
          )
        ORDER BY date, target_name, filter
    ''')
    
    nocomps_targets = cursor.fetchall()
    
    if not nocomps_targets:
        print("No targets with apphot='nocomps' found")
        conn.close()
        return
    
    print(f"Found {len(nocomps_targets)} targets with apphot='nocomps' (V-band, V/G/XX YYY pattern)\n")
    print("="*80)
    print("\nSearch strategy:")
    print("  1. Query VSX by coordinates only (using mean WCS positions)")
    print("  2. If not found, fall back to SIMBAD\n")
    print("="*80)
    
    for date, target_name, filter_name in nocomps_targets:
        # Remove 'V_ ' prefix if present
        display_name = target_name
        if target_name.startswith('V_ '):
            target_name = target_name[3:]  # Remove "V_ " prefix
            print(f"\n{date} / {display_name} → {target_name} / {filter_name}")
        else:
            print(f"\n{date} / {target_name} / {filter_name}")
        
        # Get mean RA/Dec from WCS table (use original display_name for DB query)
        cursor.execute('''
            SELECT AVG(ra_deg), AVG(dec_deg), COUNT(*)
            FROM wcs
            WHERE date = ? AND target_name = ? AND filter = ? AND success = 1
        ''', (date, display_name, filter_name))
        
        result = cursor.fetchone()
        
        if not result or result[0] is None:
            print("  No WCS data available")
            continue
        
        mean_ra, mean_dec, n_images = result
        print(f"  Mean coordinates from {n_images} WCS solutions:")
        ra_str = f"{mean_ra:.5f}°" if mean_ra is not None else "N/A"
        dec_str = f"{mean_dec:.5f}°" if mean_dec is not None else "N/A"
        print(f"    RA  = {ra_str}")
        print(f"    Dec = {dec_str}")
        
        # Query VSX by coordinates directly
        if mean_ra is not None and mean_dec is not None:
            print(f"  Querying VSX by coordinates (2 arcmin radius)...")
            time.sleep(VSX_DELAY_SECONDS)
            vsx_info = query_vsx_by_coords(mean_ra, mean_dec, radius_arcmin=2.0)
            
            if vsx_info:
                print(f"    ✓ Found in VSX by coordinates:")
                print(f"      Name: {vsx_info.get('name', 'N/A')}")
                print(f"      AUID: {vsx_info.get('auid', 'N/A')}")
                print(f"      Type: {vsx_info.get('var_type', 'N/A')}")
                print(f"      Period: {vsx_info.get('period', 'N/A')} days")
                print(f"      Mag range: {vsx_info.get('mag_min_str', 'N/A')} - {vsx_info.get('mag_max_str', 'N/A')}")
                if vsx_info.get('ra_deg') and vsx_info.get('dec_deg'):
                    print(f"      VSX coords: RA={vsx_info.get('ra_deg'):.5f}° Dec={vsx_info.get('dec_deg'):.5f}°")
                    sep_arcsec = calculate_separation(mean_ra, mean_dec, 
                                                     vsx_info['ra_deg'], vsx_info['dec_deg'])
                    print(f"      Separation: {sep_arcsec:.1f} arcsec")
                    if sep_arcsec > 60:
                        print(f"      ⚠ WARNING: Large separation ({sep_arcsec/60:.1f} arcmin) - verify target!")
            else:
                print(f"    ❌ VSX coordinate search: no variables found within 2 arcmin")
                # Try SIMBAD cone search as a final fallback
                print(f"    → Trying SIMBAD cone search (2 arcmin)...")
                time.sleep(VSX_DELAY_SECONDS)
                simbad_info = query_simbad_by_coords(mean_ra, mean_dec, radius_arcmin=2.0)
                if simbad_info:
                    sep_arcsec = calculate_separation(mean_ra, mean_dec, simbad_info.get('ra_deg'), simbad_info.get('dec_deg'))
                    print(f"    ✓ SIMBAD match: {simbad_info.get('name', 'N/A')}")
                    if simbad_info.get('otype'):
                        print(f"      Type: {simbad_info.get('otype')}")
                    if simbad_info.get('vmag') is not None:
                        print(f"      Vmag: {simbad_info.get('vmag')}")
                    ra_disp = simbad_info.get('ra_deg')
                    dec_disp = simbad_info.get('dec_deg')
                    ra_disp = f"{ra_disp:.5f}°" if ra_disp is not None else "N/A"
                    dec_disp = f"{dec_disp:.5f}°" if dec_disp is not None else "N/A"
                    print(f"      SIMBAD coords: RA={ra_disp} Dec={dec_disp}")
                    print(f"      Separation: {sep_arcsec:.1f} arcsec")
                    if sep_arcsec > 60:
                        print(f"      ⚠ WARNING: Large separation ({sep_arcsec/60:.1f} arcmin) - verify target!")
                else:
                    print(f"    → SIMBAD: no objects found within 2 arcmin")
        else:
            print(f"  ⚠ No WCS coordinates available for VSX search")
    
    print("\n" + "="*80)
    conn.close()

if __name__ == '__main__':
    main()
