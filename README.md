# Wombat Photometry Pipeline

Automated backend for processing astronomical FITS observations into AAVSO-ready variable-star photometry reports. Data flows through six successive phases — from raw calibration frames to a submitted magnitude report.

## Prerequisites

- Python 3.9+
- [ASTAP](https://www.hnsky.org/astap.htm) star-atlas plate solver installed
- Required Python packages: `pip install -r requirements.txt`
- An AAVSO observer code (registration at aavso.org)

## Data Directory Layout

```
data/
└── 20240115/               # One subdirectory per night (any name)
    ├── Bias/               # Raw bias frames (.fits)
    ├── Flat/               # Raw flat frames (.fits) — organised by filter automatically
    │   └── FlatWizard/     # Optional: N.I.N.A FlatWizard output location
    └── Light/
        └── RZ_Cas/         # One subdirectory per target
            └── *.fits      # Science frames
```

---

## Full Pipeline Run

Run all six phases in sequence with a single command:

```bash
python pipeline.py --data-dir ./data --obscode MYCODE
```

All phases are executed automatically. The sections below describe each phase and how to run it in isolation.

---

## Phase 1 & 2 — Directory Scan and Calibration Frame Creation

**What it does:**
Walks every night directory under `--data-dir`, registers bias and flat counts in the database, organises loose flat frames into per-filter subdirectories (`FlatV/`, `FlatB/`, etc.), and median-combines frames into master bias and master flat FITS files.

**Run in isolation (`--mastercalproc` stops after this phase):**

```bash
# Scan directories and populate the database only — no plate solving or photometry
python pipeline.py --data-dir ./data --mastercalproc

# Process a single night directory directly
python pipeline.py --data-dir ./data/20240115 --mastercalproc

# Preview what would happen without touching any files
python pipeline.py --data-dir ./data --mastercalproc --dry-run
```

**Outputs:**
- `wombatpipeline.db` — SQLite database populated with `cal` and `target` rows
- `data/20240115/Bias/master_bias.fits`
- `data/20240115/Flat/FlatV/master_flat_V.fits` (one per filter)

---

## Phase 3 — Science Frame Calibration and Plate Solving

**What it does:**
For each pending target, subtracts the nearest master bias and divides by the nearest master flat (matched by date and filter), then plate-solves the calibrated frames with ASTAP to obtain a WCS astrometric solution. Results are stored in the `wcs` table.

**Run in isolation:**

```bash
# Only calibrate and plate-solve (skip directory scan)
python pipeline.py --data-dir ./data --phase3-only

# Custom ASTAP path
python pipeline.py --data-dir ./data --phase3-only \
    --astap-path "D:/tools/astap/astap_cli.exe"

# If ASTAP struggles to solve, hint the field-of-view height (arcminutes)
python pipeline.py --data-dir ./data --phase3-only --fov-height 120

# Let ASTAP auto-detect FOV (useful when image scale varies between nights)
python pipeline.py --data-dir ./data --phase3-only --fov-auto

# Remove ASTAP's .ini and .wcs sidecar files after solving
python pipeline.py --data-dir ./data --phase3-only --cleanup
```

**Outputs:**
- WCS keywords written into calibrated FITS headers (`CRVAL1`, `CRVAL2`, CD matrix)
- `wcs` database table rows with RA/Dec, solve time, star count, and FOV

---

## Phase 4 — Target Identification and Comparison Star Retrieval

**What it does:**
Queries AAVSO VSX for the variable-star coordinates and metadata, then queries AAVSO VSP for comparison-star sequences within the field of view. Filters out stars outside the image footprint or beyond usable brightness limits, and automatically selects a check star (T2).

**Run in isolation:**

```bash
python pipeline.py --data-dir ./data --phase4-only

# Process a single night
python pipeline.py --data-dir ./data/20240115 --phase4-only
```

**Outputs:**
- VSX target info cached per target (RA/Dec, period, variability type, AUID)
- VSP comparison-star list stored per target for use in Phase 5

---

## Phase 5 — Aperture Photometry

**What it does:**
For every calibrated, plate-solved frame, projects each star's RA/Dec to pixel coordinates via WCS, measures flux through a circular aperture with sky annulus, computes instrumental magnitudes with full error propagation (Poisson + readnoise), and records timestamps in JD, HJD, and BJD(TDB) alongside airmass. Results are written to a tab-separated `.tbl` photometry table.

**Run in isolation:**

```bash
python pipeline.py --data-dir ./data --phase5-only

# Use multiple CPU cores for parallel frame processing
python pipeline.py --data-dir ./data --phase5-only --max-workers 8
```

**Outputs:**
- `data/20240115/Light/RZ_Cas/RZ_Cas_V_photometry.tbl` — per-image rows containing:
  - `JD_UTC`, `HJD_UTC`, `BJD_TDB` timestamps
  - `AIRMASS`, `EXPTIME`, `CCD-TEMP`
  - Per-star columns: `Source-Sky_T1`, `Source_AMag_T1`, `rel_flux_T1`, etc.

---

## Phase 6 — Magnitude Transformation and AAVSO Report Generation

**What it does:**
Applies a colour-index transformation to convert instrumental magnitudes to the standard photometric system using the ensemble of comparison stars and their catalogue magnitudes. Then writes an AAVSO Extended Format report ready for direct upload to the AID database.

**Run in isolation:**

```bash
# Generate AAVSO reports for all targets with completed photometry
python pipeline.py --data-dir ./data --phase6-only --obscode MYCODE

# Specify a single night
python pipeline.py --data-dir ./data/20240115 --phase6-only --obscode MYCODE
```

**Outputs:**
- `data/20240115/Light/RZ_Cas/AAVSO_AID_Report_RZ_Cas_V.txt` — AAVSO Extended Format, e.g.:

```
#TYPE=Extended
#OBSCODE=MYCODE
#SOFTWARE=WombatPipeline
#DELIM=,
#DATE=HJD
#OBSTYPE=CCD
#NAME,DATE,MAG,MERR,FILT,TRANS,MTYPE,CNAME,CMag,KNAME,KMag,AMASS,GROUP,CHART,NOTES
RZ Cas,2400000.12345,7.823,0.012,V,NO,STD,105,7.914,132,8.234,1.234,1,X12345Z,
```

---

## Common Options

| Flag | Default | Description |
|------|---------|-------------|
| `--data-dir PATH` | `./data` | Root directory of night subdirectories, or a single night directory |
| `--db-path PATH` | `wombatpipeline.db` | SQLite database file |
| `--astap-path PATH` | `C:/Program Files/astap/astap_cli.exe` | ASTAP CLI executable |
| `--obscode CODE` | `KSCA` | Your AAVSO observer code |
| `--dry-run` | off | Preview actions without writing any files or database rows |
| `--mastercalproc` | off | Run Phase 1 & 2, then stop |
| `--ffwcsproc` | off | Run Phases 1 through 3, then stop after plate solving |
| `--phase3-only` | off | Run Phase 3 only (calibration + plate solving) |
| `--phase4-only` | off | Run Phase 4 only (VSX/VSP queries) |
| `--phase5-only` | off | Run Phase 5 only (aperture photometry) |
| `--phase6-only` | off | Run Phase 6 only (transformation + AAVSO report) |
| `--wcs-quality` | off | Print the WCS data-quality report, then exit |
| `--reset-phase {4,5,6}` | unset | Reset database state so the selected phase can be rerun |
| `--fov-height N` | unset | Hint ASTAP field-of-view height in arcminutes |
| `--fov-auto` | off | Tell ASTAP to auto-detect FOV |
| `--cleanup` | off | Delete ASTAP sidecar files after plate solving |
| `--max-workers N` | CPU count | Parallel workers for Phase 5 |
| `--nights-limit N` | unlimited | Cap the number of nights during a full run |
| `--cloud-sigma N` | `3.0` | Sigma threshold for rejecting cloudy Phase 5 frames |

Run `python pipeline.py --help` for the authoritative CLI syntax.

---

## Processing Flow Summary

```
data/YYYYMMDD/
│
│  Phase 1 & 2: Scan + Build Calibrations
├─ Bias/ + Flat/  ──────────────────────────►  master_bias.fits
│                                               master_flat_<filter>.fits
│
│  Phase 3: Calibrate + Plate Solve
├─ Light/<target>/*.fits  ──────────────────►  Reduced_images/*_cal.fits  (WCS in header)
│
│  Phase 4: Identify Target + Comparison Stars
├─ VSX API ─────────────────────────────────►  target RA/Dec, AUID, period
├─ VSP API ─────────────────────────────────►  comp star sequence, check star (T2)
│
│  Phase 5: Aperture Photometry
├─ Reduced_images/*_cal.fits ───────────────►  <target>_<filter>_photometry.tbl
│
│  Phase 6: Transform + Report
└─ *_photometry.tbl ────────────────────────►  AAVSO_AID_Report_<target>_<filter>.txt
```

---

## Python API

The pipeline can also be driven programmatically:

```python
from pathlib import Path

from pipeline import WombatPipeline

p = WombatPipeline(
    data_dir='./data',
    db_path='wombatpipeline.db',
    astap_path='C:/Program Files/astap/astap_cli.exe',
    dry_run=False,
)
p.setup_database()

# Run the full pipeline
p.run(obscode='MYCODE')

# Or run individual phases
p.process_night(Path('./data/20240115'))                  # Phase 1 & 2
p.process_science_targets(['20240115'])                   # Phase 3
p.process_phase4_photometry(nights=['20240115'])          # Phase 4
p.process_phase5_aperture_photometry(nights=['20240115']) # Phase 5
p.process_phase6_aavso_reports(obscode='MYCODE',         # Phase 6
                                nights=['20240115'])
p.close()
```

---

## Database Tables

| Table | Key columns | Description |
|-------|-------------|-------------|
| `target` | `date`, `target_name`, `filter` | Science targets with status flags (`proc_bias`, `proc_flat`, `apphot`, `submitted`) |
| `cal` | `date`, `cal_type`, `filter` | Calibration frame inventory |
| `wcs` | `date`, `target_name`, `filter`, `filename` | Per-frame plate-solving results |

View the database with the [JavaFX frontend](frontend/README.md) or any SQLite browser.
