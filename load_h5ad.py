#!/usr/bin/env python3
"""
Analyse epithelial_bcc_and_normal.h5ad
Steps:
  1. Load the file
  2. Print all obs (cell metadata) column names
  3. Search for annotation columns related to hair-follicle / skin compartment keywords
  4. Print all unique values for matched annotation columns
  5. Export full obs metadata to epithelial_metadata.csv
"""

import sys
import re
import subprocess

# ---------------------------------------------------------------------------
# 1. Ensure dependencies are present
# ---------------------------------------------------------------------------
def ensure_pkg(pkg_import, pkg_install=None):
    try:
        __import__(pkg_import)
    except ModuleNotFoundError:
        print(f"Installing {pkg_install or pkg_import} …")
        subprocess.check_call([sys.executable, "-m", "pip", "install", pkg_install or pkg_import, "-q"])

ensure_pkg("anndata")
ensure_pkg("scanpy")

import anndata as ad  # noqa: E402

# ---------------------------------------------------------------------------
# 2. Download file if missing / empty, then load
# ---------------------------------------------------------------------------
H5AD_PATH = "epithelial_bcc_and_normal.h5ad"
H5AD_URL = (
    "https://cellgeni.cog.sanger.ac.uk/spatial-skin-atlas/scrnaseq/"
    "epithelial_bcc_and_normal.h5ad"
)

import os  # noqa: E402

def _download(url: str, dest: str) -> None:
    import urllib.request
    print(f"  Downloading from {url}")
    print("  (this may take a few minutes for a large file …)")
    urllib.request.urlretrieve(url, dest)
    size_mb = os.path.getsize(dest) / 1e6
    print(f"  Download complete: {size_mb:.1f} MB")

if not os.path.exists(H5AD_PATH) or os.path.getsize(H5AD_PATH) == 0:
    print(f"\nFile not found or empty — downloading …")
    _download(H5AD_URL, H5AD_PATH)
print(f"\n{'='*60}")
print(f"Loading {H5AD_PATH} …")
adata = ad.read_h5ad(H5AD_PATH)
print(f"  Loaded: {adata.n_obs} cells × {adata.n_vars} genes")

# ---------------------------------------------------------------------------
# 3. Print all obs column names
# ---------------------------------------------------------------------------
obs_cols = list(adata.obs.columns)
print(f"\n{'='*60}")
print(f"All obs (cell metadata) columns ({len(obs_cols)} total):")
for i, col in enumerate(obs_cols, 1):
    print(f"  {i:3d}. {col}")

# ---------------------------------------------------------------------------
# 4. Search for annotation columns related to skin / follicle compartments
# ---------------------------------------------------------------------------
KEYWORDS = [
    "ors", "bulb", "bulge", "follicle", "ife", "outer", "inner",
    "sheath", "isthmus", "sebaceous", "sweat", "transitional",
]

pattern = re.compile("|".join(KEYWORDS), flags=re.IGNORECASE)

matched_cols = [col for col in obs_cols if pattern.search(col)]

# Also search inside the *values* of categorical / string columns
value_matched_cols = []
for col in obs_cols:
    if col in matched_cols:
        continue
    series = adata.obs[col]
    try:
        unique_vals = series.unique().astype(str)
    except Exception:
        continue
    if any(pattern.search(v) for v in unique_vals):
        value_matched_cols.append(col)

print(f"\n{'='*60}")
print("Columns whose NAME matches follicle/skin keywords:")
if matched_cols:
    for c in matched_cols:
        print(f"  • {c}")
else:
    print("  (none)")

print("\nAdditional columns whose VALUES contain follicle/skin keywords:")
if value_matched_cols:
    for c in value_matched_cols:
        print(f"  • {c}")
else:
    print("  (none)")

all_annotation_cols = matched_cols + value_matched_cols

# ---------------------------------------------------------------------------
# 5. Print unique values for every matched annotation column
# ---------------------------------------------------------------------------
print(f"\n{'='*60}")
print("Unique values for matched annotation columns:")
for col in all_annotation_cols:
    unique_vals = sorted(adata.obs[col].dropna().astype(str).unique())
    print(f"\n  [{col}]  ({len(unique_vals)} unique values)")
    for v in unique_vals:
        print(f"    - {v}")

# ---------------------------------------------------------------------------
# 6. Export full obs metadata to CSV (barcodes as first column)
# ---------------------------------------------------------------------------
OUT_CSV = "epithelial_metadata.csv"
df = adata.obs.copy()
df.index.name = "barcode"
df.reset_index(inplace=True)
df.to_csv(OUT_CSV, index=False)
print(f"\n{'='*60}")
print(f"Exported full obs metadata → {OUT_CSV}")
print(f"  Shape: {df.shape[0]} rows × {df.shape[1]} columns")
print(f"  Columns: {list(df.columns)}")
print("Done.")
