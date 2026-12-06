"""Gambar 2 (uji lintas tahun, aturan dibandingkan pada luas sama) dan Gambar 3 (peta prioritas 2027) untuk artikel v5 (data v9).
Warna: slot 1-3 palet referensi dataviz (biru, oranye, aqua dicek validator); label nilai ditulis karena oranye <3:1.
"""
import pandas as pd, geopandas as gpd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import os, re
H = Path(__file__).parent; D = H / "data"
SRC = Path(os.environ["DATA_DIR"]) if "DATA_DIR" in os.environ else H.parent / "GEAR_UP" / "data"
AQUA = "#00b894"
BLUE, ORANGE, GRAY, INK, INK2, GRID = "#257de0", "#f47230", "#8a8a8a", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": "#bbbbbb"})

# Gambar 1: deteksi di gambut per tahun; 2026 belum lengkap (s.d. 2 Nov, Sep-Nov dari NRT) jadi diberi arsir
fmt = lambda v: f"{v:,.0f}".replace(",", ".")
txt = (D / "hasil_firms_v5.txt").read_text(encoding="utf-8") + chr(10) + (D / "gambaran_2026.txt").read_text(encoding="utf-8")
yrs = [(int(y), int(n.replace(",", ""))) for y, n in re.findall(r"^(\d{4}): .*?di gambut ([\d,]+)", txt, re.M)]
assert [y for y, _ in yrs] == list(range(2019, 2027)), yrs
fig, ax = plt.subplots(figsize=(6.3, 2.8))
for y, n in yrs:
    part = y == 2026
    ax.bar(y, n, color="white" if part else BLUE, edgecolor=BLUE, hatch="////" if part else None, lw=0.8, width=0.6)
    ax.text(y, n + 2000, fmt(n) + ("*" if part else ""), ha="center", va="bottom", fontsize=8)
ax.set_xticks([y for y, _ in yrs]); ax.set_ylabel("Deteksi titik panas di gambut")
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: fmt(v)))
ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False)
ax.set_ylim(0, 195000)
ax.text(2022.5, 150000, "*2026 sampai 2 November;" + chr(10) + "September–November dari data NRT", ha="center", va="center", fontsize=7, color=INK2)
fig.tight_layout(); fig.savefig(D / "gambar1_deteksi_tahunan_v9.png", dpi=300)

R = pd.read_csv(D / "rolling_v9.csv")
fig, axes = plt.subplots(1, 2, figsize=(6.3, 3.0), sharey=True)
w = 0.27
for ax, f, title in zip(axes, ("0.01", "0.1"), ("a. Sel prioritas 1% luas gambut", "b. Sel prioritas 10% luas gambut")):
    for off, col, c, lab in ((-w, f"hist_{f}", BLUE, "Aturan riwayat"), (0, f"comb_{f}", ORANGE, "Aturan gabungan"), (w, f"spat_{f}", AQUA, "Aturan spasial 3×3")):
        v = R[col] * 100
        ax.bar(R.test + off, v, width=w - 0.03, color=c, label=lab)
        for x, y in zip(R.test + off, v): ax.text(x, y + 0.7, f"{y:.0f}", ha="center", va="bottom", fontsize=5.2)
    ax.axhline(float(f) * 100, ls="--", color=INK2, lw=1, label="Penempatan acak (= persen luas)")
    ax.set_title(title, fontsize=9, loc="left"); ax.set_xticks(R.test); ax.set_xlabel("Tahun uji")
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("Sel-hari kebakaran tertangkap (%)")
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=4, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.91)); fig.savefig(D / "gambar2_uji_rolling_v9.png", dpi=300)

P = pd.read_csv(D / "prioritas_2027_v9.csv")
idn = gpd.read_file(SRC / "idn_adm0_simplified.geojson")
peat = gpd.clip(gpd.read_file(SRC / "peatmap/asia/Asia/SEA_Peatland.shp").to_crs(4326).cx[94:142, -11.5:6.5], idn)
fig, ax = plt.subplots(figsize=(6.3, 2.9))
idn.plot(ax=ax, color="#f2f2f2", edgecolor="#bbbbbb", lw=0.3)
peat.plot(ax=ax, color="#d9d2c3", lw=0)
for kelas, c, s, lab in (("10%", ORANGE, 0.6, "_"), ("1%", BLUE, 1.6, "_")):
    q = P[P.kelas == kelas]; ax.scatter(q.lon, q.lat, s=s, color=c, lw=0, label=lab)

ax.set_xlim(94, 141.5); ax.set_ylim(-11, 6.5); ax.set_aspect("equal")
ax.set_xticks(range(95, 145, 10)); ax.set_xticklabels([f"{x}°BT" for x in range(95, 145, 10)], fontsize=6.5)
ax.set_yticks([-10, -5, 0, 5]); ax.set_yticklabels(["10°LS", "5°LS", "0°", "5°LU"], fontsize=6.5)
ax.tick_params(length=2); ax.set_xlabel(""); ax.set_ylabel(""); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
x0, y0, L = 128, -10.2, 500 / 111.32  # skala 500 km di dekat khatulistiwa
ax.plot([x0, x0 + L], [y0, y0], color=INK, lw=1.5); ax.text(x0 + L / 2, y0 + 0.35, "500 km", ha="center", fontsize=6.5)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
hs = [Line2D([], [], marker="o", ls="", color=BLUE, ms=4, label="Sel prioritas 1% (1.205 sel), daftar 2027"),
      Line2D([], [], marker="o", ls="", color=ORANGE, ms=3, label="Sel prioritas 1-10% (10.841 sel)"),
      Patch(color="#d9d2c3", label="Lahan gambut di Indonesia (PEATMAP)")]
ax.legend(handles=hs, loc="lower left", frameon=False, fontsize=7)
fig.tight_layout(); fig.savefig(D / "gambar3_peta_prioritas_v9.png", dpi=300)

# Gambar 4: alur sistem
fig, ax = plt.subplots(figsize=(6.3, 1.9)); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(-0.15, 2.3)
boxes = [(0.05, "Masukan|CSV FIRMS VIIRS|PEATMAP|geoBoundaries"), (2.05, "Praproses|saring tipe &|keyakinan|saring sumber statis|sel 0,01° × sel-hari"),
         (4.05, "Peringkat|riwayat (utama)|+ 3 pembanding|(tanpa pelatihan|model)"), (6.05, "Uji lintas tahun|rolling-origin|tangkapan, recall,|bootstrap mingguan"),
         (8.05, "Keluaran|CSV, GeoJSON, KML|peta & tabel provinsi|→ BPBD, MPA")]
boxes = [(x, t.replace("|", chr(10))) for x, t in boxes]
for x, t in boxes:
    ax.add_patch(plt.Rectangle((x, 0.35), 1.85, 1.9, fc="#eef4fc", ec=BLUE, lw=0.8))
    ax.text(x + 0.925, 1.3, t, ha="center", va="center", fontsize=7.6, linespacing=1.25)
for x in (1.9, 3.9, 5.9, 7.9):
    ax.annotate("", xy=(x + 0.15, 1.3), xytext=(x, 1.3), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.0, mutation_scale=9, shrinkA=0, shrinkB=0))
ax.text(5, 0.05, "Diulang tiap tahun dengan menambah berkas FIRMS tahun terakhir (sekitar 3 menit di laptop)", ha="center", fontsize=7.6, color=INK2)
fig.tight_layout(); fig.savefig(D / "gambar4_alur_sistem_v9.png", dpi=300)
print("ok")
