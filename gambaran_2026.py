"""Ringkasan deteksi 2026 dengan aturan yang sama seperti analisis_firms_v5.py (untuk Gambar 1).
Catatan: baris NRT (Sep-2 Nov 2026) tidak punya kolom type; unduh_firms_2026.py mengisinya 0.
"""
import os, pandas as pd, geopandas as gpd
from pathlib import Path
HERE = Path(__file__).parent
SRC = Path(os.environ["DATA_DIR"]) if "DATA_DIR" in os.environ else HERE.parent / "GEAR_UP" / "data"
peat = gpd.read_file(SRC / "peatmap/asia/Asia/SEA_Peatland.shp").to_crs(4326).explode(index_parts=False)[["geometry"]]
idn = gpd.read_file(SRC / "idn_adm0_simplified.geojson").to_crs(4326)
peat = gpd.overlay(peat.cx[94:142, -11.5:6.5], idn[["geometry"]], how="intersection").explode(index_parts=False)[["geometry"]]
df = pd.read_csv(SRC / "viirs-snpp_2026_Indonesia.csv")
raw = len(df)
f = df[(df["type"] == 0) & (df.confidence != "l")].copy()
pts = gpd.GeoDataFrame(f, geometry=gpd.points_from_xy(f.longitude, f.latitude), crs=4326)
j = gpd.sjoin(pts, peat, predicate="within", how="left"); j = j[~j.index.duplicated()]
g = f[j.index_right.notna().values]
m = g.acq_date.str[5:7].astype(int)
line = (f"2026: mentah {raw:,}; tersaring {len(f):,}; di gambut {len(g):,} ({len(g)/len(f):.1%}); "
        f"Agu-Okt {m.isin([8,9,10]).mean():.1%}; malam {(g.daynight=='N').mean():.1%}; "
        f"NRT di gambut {(g.source=='NRT').mean():.1%}; tanggal terakhir {g.acq_date.max()}")
(HERE / "data" / "gambaran_2026.txt").write_text(line, encoding="utf-8")
print(line)
