"""Runs the whole pipeline in order. Step 03 (6-model stability, ~20 min) is resumable; step 08 (nested CV) ~15 min."""
import subprocess, sys
steps = ["01_preprocess.py", "02_deg.py", "03_stable_biomarkers.py", "04_threshold_sensitivity.py", "05_lubrication_association.py",
         "06_pathway.py", "07_external_validation.py", "08_nested_cv.py", "09_marker_score_association.py", "10_figures.py"]
for s in steps:
    print(f"\n===== {s} =====", flush=True)
    if subprocess.run([sys.executable, s]).returncode != 0: sys.exit(f"{s} failed")
