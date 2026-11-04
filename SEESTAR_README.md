# Seestar S50 Photometry Pipeline

This pipeline processes data from the Seestar S50 telescope, which does not use bias or flat field calibration. The pipeline focuses on WCS solving and aperture photometry.

## Overview

The Seestar S50 telescope produces uncalibrated images that require:
1. **WCS Solving**: Plate solving to determine celestial coordinates
2. **Aperture Photometry**: Measuring star brightnesses using comparison stars from AAVSO VSP

## Data Structure

Seestar data is organized as:
```
data/Seestar/
├── YYYY-MM-DD/
│   └── LIGHT/
│       ├── TargetName1/
│       │   ├── Light_TargetName1_10.0s_IRCUT_YYYYMMDD-HHMMSS.fits
│       │   └── ...
│       └── TargetName2/
│           └── ...
```

## Database

The pipeline uses a separate database (`seestar_pipeline.db`) with three tables:

### `target` table
- Tracks observation nights and targets
- Fields: `date`, `target_name`, `filter`, `num_images`, `wcs_solved`, `apphot`, `submitted`, `chart_id`, `variable_auid`, `check_star_label`

### `wcs` table
- Stores WCS solving results for each frame
- Fields: `date`, `target_name`, `filter`, `filename`, `success`, `ra_deg`, `dec_deg`, `solve_time`, `num_stars`, `fov_deg`, `error_message`, `timestamp`

### `photometry` table
- Stores photometry results for each frame
- Fields: `date`, `target_name`, `filter`, `filename`, `jd`, `hjd`, `airmass`, `variable_mag`, `variable_error`, `check_mag`, `num_comp_stars`, `zero_point`

## Usage

### Initialize and Scan Data

```python
from seestar_pipeline import SeestarPipeline

# Create pipeline instance
pipeline = SeestarPipeline(
    data_dir='./data/Seestar',
    db_path='seestar_pipeline.db',
    astap_path='C:/Program Files/astap/astap_cli.exe'
)

# Setup database
pipeline.setup_database()

# Scan all nights and populate database
pipeline.scan_all_nights()
```

### Command Line Usage

```bash
# Scan all nights
python seestar_pipeline.py --scan

# Solve WCS for every target in a night
python seestar_pipeline.py --solve-wcs 2024-09-01

# Solve WCS for specific target
python seestar_pipeline.py --solve-wcs 2024-09-01 SA112 IRCUT

# Dry run mode (no database/file modifications)
python seestar_pipeline.py --scan --dry-run
```

### WCS Solving

The pipeline uses ASTAP for plate solving:
- Default FOV for Seestar S50: **71 arcminutes** (vertical FOV)
- Automatically tries multiple FOV values if initial solve fails
- Stores WCS solution in FITS header and `.wcs` file

```python
# Solve WCS for a specific target
pipeline.solve_wcs_for_target(
    date='2024-09-01',
    target_name='SA112',
    filter_name='IRCUT'
)
```

### Aperture Photometry

Perform aperture photometry after WCS solving:

```python
# Get solved FITS files
target_dir = Path('./data/Seestar/2024-09-01/LIGHT/SA112')
fits_files = sorted(target_dir.glob('*.fits'))

# Query VSX for variable star info
vsx_info = pipeline.query_vsx('SA112')

# Query VSP for comparison stars
# (Need target coordinates from first solved image)
with fits.open(fits_files[0]) as hdul:
    wcs = WCS(hdul[0].header)
    # ... extract RA/Dec

vsp_data = pipeline.query_vsp_photometry(
    target_ra=ra_deg,
    target_dec=dec_deg,
    fov_arcmin=71,
    target_name='SA112'
)

# Prepare stars dictionary
stars_dict = {
    'variable': {
        'ra': vsx_info['ra'],
        'dec': vsx_info['dec']
    },
    'comp_stars': vsp_data['comp_stars'],
    'check_star': vsp_data['comp_stars'][0]  # Select appropriate check star
}

# Aperture parameters (in pixels)
aperture_params = {
    'aperture': 10,
    'inner_annulus': 15,
    'outer_annulus': 25
}

# Perform photometry
results = pipeline.perform_aperture_photometry(
    fits_files=fits_files,
    stars_dict=stars_dict,
    vsx_info=vsx_info,
    aperture_params=aperture_params,
    filter_name='IRCUT',
    output_file='photometry_SA112.csv'
)
```

## Key Differences from WOMBAT Pipeline

| Feature | WOMBAT Pipeline | Seestar Pipeline |
|---------|----------------|------------------|
| **Calibration** | Bias & Flat field | None (raw data) |
| **Database** | `wombatpipeline.db` | `seestar_pipeline.db` |
| **Data Location** | `./data/YYYY-MM-DD` | `./data/Seestar/YYYY-MM-DD` |
| **Filter** | Multiple (B, V, R, I) | IRCUT (default) |
| **FOV** | Variable | Fixed (~71 arcmin) |

## Workflow

Process every target in a night, reusing existing WCS solutions:
```bash
python workflow_seestar.py 2024-09-01 --no-solve
```

1. **Scan Nights**: Populate database with target information
   ```bash
   python seestar_pipeline.py --scan
   ```

2. **Solve WCS**: Plate solve all images for each target
   ```bash
   python seestar_pipeline.py --solve-wcs 2024-09-01 SA112 IRCUT
   ```

3. **Query VSP**: Get comparison stars for the target field

4. **Photometry**: Perform aperture photometry on solved images

5. **Export Results**: Generate AAVSO-format reports (to be implemented)

## Future Enhancements

- [ ] Automatic VSP query and comparison star selection
- [ ] AAVSO report generation (similar to WOMBAT pipeline)
- [ ] Batch processing of multiple targets
- [ ] Web interface integration
- [ ] Database merging with WOMBAT pipeline
- [ ] Automatic check star selection
- [ ] SNR-based error estimation
- [ ] Multi-aperture photometry optimization

## Notes

- Seestar S50 specifications:
  - Aperture: 50mm
  - Focal Length: 250mm
  - FOV: 1.77° × 1.19° (106' × 71')
  - Filter: IRCUT (default)
  
- The pipeline assumes FITS files have basic header information (`DATE-OBS`, `EXPTIME`, etc.)
- WCS solutions are stored in both FITS headers and separate `.wcs` files
- Observatory location is extracted from FITS headers or uses a default location
