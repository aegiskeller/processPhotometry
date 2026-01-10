# Resource Management Guide

## Problem
When running the pipeline with `--scan-only` or processing many nights, the process can consume significant system resources, making your machine unresponsive.

## Solutions

### 1. **Scan Only Mode** (`--scan-only`)
Only scans directories and populates the database without processing science targets.

```powershell
python pipeline.py --scan-only
```

This stops after Phase 1 & 2 (directory scan and calibration), which is much less resource-intensive than the full pipeline.

### 2. **Limit Number of Nights** (`--nights-limit N`)
Process only the first N nights instead of all nights in your data directory.

```powershell
# Process only the first 5 nights
python pipeline.py --nights-limit 5

# Combine with scan-only to just scan 3 nights
python pipeline.py --scan-only --nights-limit 3
```

### 3. **Control Parallel Workers** (`--max-workers N`)
Limit the number of parallel workers to reduce CPU and memory usage.

```powershell
# Use only 2 CPU cores instead of all available
python pipeline.py --max-workers 2

# Use only 1 worker (sequential processing)
python pipeline.py --max-workers 1
```

### 4. **Combine Options for Best Results**

```powershell
# Scan only 10 nights with single-threaded processing
python pipeline.py --scan-only --nights-limit 10 --max-workers 1

# Process 5 nights with 2 workers
python pipeline.py --nights-limit 5 --max-workers 2
```

## Recommendations

**For Resource-Constrained Systems:**
- Use `--max-workers 1` or `--max-workers 2` to prevent CPU overload
- Use `--nights-limit` to process data in batches (e.g., 5-10 nights at a time)
- Use `--scan-only` first to populate the database, then run phase-specific processing

**Example Workflow:**
```powershell
# Step 1: Scan all data with limited resources
python pipeline.py --scan-only --max-workers 1

# Step 2: Process science targets in batches
python pipeline.py --phase3-only --nights-limit 10 --max-workers 2

# Step 3: Continue with remaining phases
python pipeline.py --phase4-only
python pipeline.py --phase5-only
```

## All Available Flags

- `--scan-only` - Stop after directory scan and database population
- `--nights-limit N` - Limit number of nights to process
- `--max-workers N` - Maximum number of parallel workers (default: CPU count)
- `--dry-run` - Show what would be done without making changes
- `--phase3-only` - Only process science targets (skip scan)
- `--phase4-only` - Only process photometry setup
- `--phase5-only` - Only process aperture photometry
- `--phase6-only` - Only generate AAVSO reports
- `--cleanup` - Remove ASTAP-generated files after processing
- `--data-dir PATH` - Specify data directory (default: ./data)
- `--db-path PATH` - Specify database path (default: wombatpipeline.db)

## Monitoring Resource Usage

**Windows PowerShell:**
```powershell
# Check CPU and memory usage while pipeline runs
Get-Process python | Format-Table CPU, PM, WS -AutoSize
```

**Task Manager:**
- Press `Ctrl+Shift+Esc` to open Task Manager
- Monitor Python process CPU and Memory usage on the Processes tab
