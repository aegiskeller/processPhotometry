# Seestar S50 Pipeline Summary

## What Was Created

I've created a complete pipeline for processing Seestar S50 telescope data with the following components:

### 1. Main Pipeline: `seestar_pipeline.py`
- **SeestarPipeline class** with methods for:
  - Database setup (separate from WOMBAT pipeline)
  - Night scanning and target detection
  - WCS plate solving using ASTAP
  - VSX and VSP queries for variable star information
  - Aperture photometry on solved images
  - Time calculation (JD, HJD, airmass)

### 2. Separate Database: `seestar_pipeline.db`
Three tables track Seestar observations:
- **target**: Stores target information (65 targets, 30,158 images)
- **wcs**: WCS solving results for each frame
- **photometry**: Photometry measurements

### 3. Documentation: `SEESTAR_README.md`
Complete guide including:
- Data structure (./data/Seestar/YYYY-MM-DD/LIGHT/TargetName/)
- Database schema
- Usage examples
- Workflow instructions
- Comparison with WOMBAT pipeline

### 4. Helper Scripts
- **check_seestar_db.py**: Quick database inspection
- **example_seestar.py**: Complete usage example

## Key Features

### No Calibration Required
Unlike the WOMBAT pipeline, Seestar data doesn't need:
- ❌ Bias frames
- ❌ Flat fields
- ✅ Only WCS solving and photometry

### Automatic FOV Detection
- Default: 71 arcminutes (Seestar S50 vertical FOV)
- Auto-adjusts if plate solving fails
- Saves successful FOV for subsequent frames

### Filter Support
- Primary: IRCUT (default)
- Also supports: LP, TG, IRCut (case variations)
- Auto-detected from FITS headers or filenames

## Current Data Summary

```
Total Targets: 65
Total Images:  30,158
Filters:
  - IRCUT: 44 targets, 25,380 images
  - LP:     1 target,    560 images
  - TG:     1 target,  1,057 images
  - IRCut: 19 targets,  3,161 images
```

## Usage Examples

### Scan All Nights
```bash
python seestar_pipeline.py --scan
```

### Solve WCS for a Target
```bash
python seestar_pipeline.py --solve-wcs 2024-09-01 SA112 IRCUT
```

### Python API
```python
from seestar_pipeline import SeestarPipeline

pipeline = SeestarPipeline()
pipeline.setup_database()
pipeline.scan_all_nights()
pipeline.solve_wcs_for_target('2024-09-01', 'SA112', 'IRCUT')
pipeline.close()
```

## Next Steps (Future Work)

To complete the pipeline, you could add:

1. **Batch WCS Solving**: Solve all unsolved images
2. **Automatic Photometry**: After WCS solving, automatically perform aperture photometry
3. **AAVSO Report Generation**: Similar to WOMBAT pipeline
4. **Web Interface**: Integrate with existing web_interface.py
5. **Database Merging**: Tools to merge Seestar and WOMBAT databases
6. **Error Estimation**: SNR-based photometric errors
7. **Multi-aperture Optimization**: Find optimal aperture sizes

## Files Created

1. `seestar_pipeline.py` - Main pipeline (870 lines)
2. `SEESTAR_README.md` - Complete documentation
3. `check_seestar_db.py` - Database checker
4. `example_seestar.py` - Usage example
5. `seestar_pipeline.db` - SQLite database (auto-created)

## Differences from WOMBAT Pipeline

| Feature | WOMBAT | Seestar |
|---------|--------|---------|
| Data Path | `./data/YYYY-MM-DD` | `./data/Seestar/YYYY-MM-DD` |
| Database | `wombatpipeline.db` | `seestar_pipeline.db` |
| Calibration | Bias + Flat | None |
| Filters | B, V, R, I, etc. | IRCUT, LP, TG |
| Structure | Multiple directories | LIGHT/TargetName |
| FOV | Variable | Fixed (~71') |

Both pipelines are independent and can be used simultaneously without conflicts.
