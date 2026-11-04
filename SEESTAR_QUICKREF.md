# Seestar Pipeline Quick Reference

## Quick Start

### 1. Initial Setup
```bash
# Scan all Seestar data and populate database
python seestar_pipeline.py --scan
```

### 2. Process a Single Target
```bash
# Process every target in every night under the data directory
python workflow_seestar.py --all --data-dir "\\Gaslight\d\Seestar" --no-solve

# Process every target in a night
python workflow_seestar.py 2024-09-01 --no-solve

# Full workflow (scan + WCS solve + VSX query)
python workflow_seestar.py 2024-09-01 SA112

# Without WCS solving (faster, for testing)
python workflow_seestar.py 2024-09-01 SA112 --no-solve
```

### 3. Check Database
```bash
# View database contents
python check_seestar_db.py
```

## Command Reference

### Main Pipeline Commands

```bash
# Scan all nights
python seestar_pipeline.py --scan

# Scan in dry-run mode (no database changes)
python seestar_pipeline.py --scan --dry-run

# Solve WCS for every target in a night
python seestar_pipeline.py --solve-wcs 2024-09-01

# Solve WCS for specific target
python seestar_pipeline.py --solve-wcs 2024-09-01 SA112 IRCUT

# Use custom data directory
python seestar_pipeline.py --data-dir ./data/Seestar --scan
```

### Workflow Script

```bash
# Process all nights and targets
python workflow_seestar.py --all --data-dir "\\Gaslight\d\Seestar" --no-solve

# Process target (auto-detects IRCUT filter)
python workflow_seestar.py 2024-09-01 SA112

# Specify filter
python workflow_seestar.py 2024-09-01 "BM Phe" LP

# Skip WCS solving
python workflow_seestar.py 2024-09-01 SA112 --no-solve

# Use a custom data directory
python workflow_seestar.py 2026-09-25 V0533Aqr IRCUT --data-dir "\\Gaslight\d\Seestar" --no-solve
```

## Python API

### Basic Usage
```python
from seestar_pipeline import SeestarPipeline

pipeline = SeestarPipeline()
pipeline.setup_database()
pipeline.scan_all_nights()
pipeline.close()
```

### Process Specific Target
```python
pipeline = SeestarPipeline()
pipeline.setup_database()

# Solve WCS
pipeline.solve_wcs_for_target('2024-09-01', 'SA112', 'IRCUT')

# Query VSX
vsx = pipeline.query_vsx('SA112')

pipeline.close()
```

### Query Database
```python
import sqlite3

conn = sqlite3.connect('seestar_pipeline.db')
cursor = conn.cursor()

# Get all targets for a night
cursor.execute('''
    SELECT target_name, filter, num_images, wcs_solved 
    FROM target 
    WHERE date = ?
''', ('2024-09-01',))

for row in cursor.fetchall():
    print(f"{row[0]}: {row[2]} images, {row[3]} solved")

conn.close()
```

## File Locations

### Data Structure
```
data/Seestar/
├── 2024-09-01/
│   └── LIGHT/
│       ├── SA112/
│       │   └── *.fits
│       └── SA113/
│           └── *.fits
├── 2024-09-09/
│   └── LIGHT/
│       └── ...
```

### Created Files
- `seestar_pipeline.db` - SQLite database
- `seestar_pipeline.py` - Main pipeline
- `workflow_seestar.py` - Workflow script
- `check_seestar_db.py` - Database checker
- `example_seestar.py` - Example usage

## Database Tables

### target
```sql
SELECT date, target_name, filter, num_images, wcs_solved, apphot 
FROM target 
ORDER BY date DESC;
```

### wcs
```sql
SELECT filename, success, ra_deg, dec_deg, solve_time 
FROM wcs 
WHERE date = '2024-09-01' AND target_name = 'SA112';
```

### photometry
```sql
SELECT filename, hjd, variable_mag, variable_error, airmass 
FROM photometry 
WHERE date = '2024-09-01' AND target_name = 'SA112'
ORDER BY hjd;
```

## Common Queries

### Find targets needing WCS solving
```python
cursor.execute('''
    SELECT date, target_name, filter, num_images 
    FROM target 
    WHERE wcs_solved = 0 AND num_images > 0
''')
```

### Count images by filter
```python
cursor.execute('''
    SELECT filter, COUNT(*), SUM(num_images) 
    FROM target 
    GROUP BY filter
''')
```

### Recent observations
```python
cursor.execute('''
    SELECT date, target_name, num_images 
    FROM target 
    ORDER BY date DESC 
    LIMIT 10
''')
```

## Tips & Notes

### FOV Settings
- Seestar S50 default: **71 arcminutes** (vertical)
- Auto-detected on first successful solve
- ASTAP tries multiple FOV values if solve fails

### Filter Names
- Watch for case variations: `IRCUT`, `IRCut`, `ircut`
- Pipeline normalizes to uppercase in database
- Common filters: IRCUT, LP, TG

### Performance
- WCS solving: ~5-10 seconds per image
- 100 images ≈ 10-15 minutes
- 1000 images ≈ 1.5-2.5 hours

### Troubleshooting

**No FITS files found**
- Check directory structure: `data/Seestar/YYYY-MM-DD/LIGHT/TargetName/`
- Verify FITS file extensions (`.fits`)

**WCS solving fails**
- Check ASTAP installation path
- Try different FOV values (60-80 arcmin range)
- Verify image has enough stars

**VSX query fails**
- Standard fields (SA112, SA113) won't be in VSX
- Check internet connection
- VSX may be temporarily unavailable

## Next Steps

After WCS solving, you can:
1. Query VSP for comparison stars
2. Perform aperture photometry
3. Generate AAVSO reports
4. Merge with WOMBAT pipeline database

See `SEESTAR_README.md` for detailed documentation.
