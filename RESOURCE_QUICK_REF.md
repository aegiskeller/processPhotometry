# Quick Reference: Preventing Resource Issues

## 🚨 If Your Machine Freezes During Pipeline Execution

### Quick Fix Commands

**Option 1: Scan Only (Least Resource Intensive)**
```powershell
python pipeline.py --scan-only --max-workers 1
```

**Option 2: Process Small Batches**
```powershell
# Process 5 nights at a time with 2 workers
python pipeline.py --nights-limit 5 --max-workers 2
```

**Option 3: Single-Threaded Processing**
```powershell
# Process everything but use only 1 CPU core
python pipeline.py --max-workers 1
```

## 📊 Understanding Resource Usage

| Command | CPU Usage | Memory Usage | Time |
|---------|-----------|--------------|------|
| `python pipeline.py` | **HIGH** (all cores) | **HIGH** | Fast |
| `python pipeline.py --max-workers 2` | **MEDIUM** (2 cores) | **MEDIUM** | Moderate |
| `python pipeline.py --max-workers 1` | **LOW** (1 core) | **LOW** | Slow |
| `python pipeline.py --scan-only` | **LOW** | **LOW** | Fast |

## 🎯 Recommended Workflow for Limited Resources

```powershell
# Step 1: Scan and populate database (low resource)
python pipeline.py --scan-only --max-workers 1

# Step 2: Process science targets in small batches
python pipeline.py --phase3-only --nights-limit 5 --max-workers 1
# Repeat for next batch:
# (You'll need to process all nights eventually, 5 at a time)

# Step 3: Complete remaining phases
python pipeline.py --phase4-only --max-workers 1
python pipeline.py --phase5-only --max-workers 1
python pipeline.py --phase6-only --max-workers 1
```

## 💡 Pro Tips

1. **Start with scan-only** to see how many nights you have:
   ```powershell
   python pipeline.py --scan-only --dry-run
   ```

2. **Monitor while running**:
   - Open Task Manager (Ctrl+Shift+Esc)
   - Watch Python process CPU and Memory
   - If it maxes out, stop (Ctrl+C) and restart with `--max-workers 1`

3. **If completely stuck**:
   - Press Ctrl+C to interrupt
   - Restart with: `python pipeline.py --max-workers 1 --nights-limit 3`

## 🔍 Troubleshooting

**Q: Pipeline still freezes even with `--max-workers 1`?**
- Try `--nights-limit 1` to process one night at a time
- Check if your data directory is on a slow drive

**Q: How do I know how many nights I have?**
```powershell
# Count directories in data folder
(Get-ChildItem .\data -Directory).Count
```

**Q: Can I resume if interrupted?**
- Yes! The pipeline checks the database and skips already-processed items
- Just run the same command again

See [RESOURCE_MANAGEMENT.md](RESOURCE_MANAGEMENT.md) for detailed documentation.
