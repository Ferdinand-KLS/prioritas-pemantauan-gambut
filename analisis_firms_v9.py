"""Peringkat prioritas pemantauan kebakaran gambut dari riwayat titik panas VIIRS S-NPP (NASA FIRMS), 2019-2026.
Langkah: saring deteksi (type=0, confidence!=low), tempatkan ke sel 0,01 deg di dalam PEATMAP, saring dugaan sumber
panas statis (porsi malam >NIGHT dan muncul di >=MONTHS bulan, dihitung dari tahun latih saja), susun peringkat
(riwayat, tahun lalu, gabungan, spasial 3x3), uji rolling-origin 2021-2026 (tangkapan sel-hari, recall sel, lift,
bootstrap blok mingguan + selisih berpasangan, pemecah seri acak 200x), lalu ekspor daftar prioritas 2027
(CSV, GeoJSON, KML 1% teratas, tabel provinsi).
Masukan di DATA_DIR: viirs-snpp_<tahun>_Indonesia.csv (2019-2026), peatmap/asia/Asia/SEA_Peatland.shp,
idn_adm0_simplified.geojson, idn_adm1_simplified.geojson. Lihat README.
Jalankan: DATA_DIR=... uv run --with geopandas --with pyogrio --with matplotlib python analisis_firms_v9.py
"""
import os, time, numpy as np, pandas as pd, geopandas as gpd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

T0 = time.time()
HERE = Path(__file__).parent
SRC = Path(os.environ["DATA_DIR"]) if "DATA_DIR" in os.environ else HERE.parent / "GEAR_UP" / "data"
OUT = HERE / "data"
CELL = 0.01
rng = np.random.default_rng(2026)
LAST = 2026  # tahun data terakhir
NIGHT = float(os.environ.get("NIGHT", "0.8")); MONTHS = int(os.environ.get("MONTHS", "9"))
SUF = os.environ.get("SUF", "")  # uji sensitivitas: keluaran ke data/sens/<SUF>
OUTW = OUT / "sens" / SUF if SUF else OUT
OUTW.mkdir(parents=True, exist_ok=True)

peat = gpd.read_file(SRC / "peatmap/asia/Asia/SEA_Peatland.shp").to_crs(4326).explode(index_parts=False)[["geometry"]]
idn = gpd.read_file(SRC / "idn_adm0_simplified.geojson").to_crs(4326)
peat = gpd.overlay(peat.cx[94:142, -11.5:6.5], idn[["geometry"]], how="intersection").explode(index_parts=False)[["geometry"]]
peat_area_km2 = peat.to_crs(6933).area.sum() / 1e6
cell_km2 = (CELL * 111.32) ** 2
NCELL = peat_area_km2 / cell_km2

def load(year):
    df = pd.read_csv(SRC / f"viirs-snpp_{year}_Indonesia.csv", usecols=["latitude", "longitude", "acq_date", "confidence", "type", "daynight"])
    df = df[(df["type"] == 0) & (df["confidence"] != "l")].copy()
    pts = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.longitude, df.latitude), crs=4326)
    inp = gpd.sjoin(pts, peat, predicate="within", how="left")
    inp = inp[~inp.index.duplicated()]
    df = df[inp["index_right"].notna().values].copy()
    df["i"] = np.floor(df.latitude / CELL).astype(int); df["j"] = np.floor(df.longitude / CELL).astype(int)
    df["cell"] = df.i.astype(str) + "_" + df.j.astype(str)
    df["year"] = year
    df["month"] = df.acq_date.str[5:7].astype(int); df["night"] = df.daynight.eq("N")
    return df[["i", "j", "cell", "acq_date", "year", "month", "night"]]

pk = pd.concat([load(y) for y in range(2019, LAST + 1)], ignore_index=True)
T_LOAD = time.time() - T0

def static_cells(tr):
    """Dugaan sumber panas statis (pabrik, suar): >80% deteksi malam dan muncul di >=9 bulan kalender."""
    g = tr.groupby("cell").agg(night=("night", "mean"), months=("month", "nunique"))
    return set(g[(g.night > NIGHT) & (g.months >= MONTHS)].index)

def hist_table(tr):
    g = tr.groupby("cell").agg(years=("year", "nunique"), cd=("acq_date", "nunique")).reset_index()
    return g

def rank_hist(tr, excl=frozenset()):
    g = hist_table(tr); g = g[~g.cell.isin(excl)]
    # nilai seri dipecah menurut kode sel (urutan string, naik)
    return list(g.sort_values(["years", "cd", "cell"], ascending=[False, False, True]).cell)

def rank_hist_random(g, rng):
    g = g.copy()
    g["u"] = rng.random(len(g))
    return list(g.sort_values(["years", "cd", "u"], ascending=False).cell)

def rank_prev(tr_prev, excl=frozenset()):
    g = tr_prev.groupby("cell").acq_date.nunique().rename("cd").reset_index(); g = g[~g.cell.isin(excl)]
    return list(g.sort_values(["cd", "cell"], ascending=[False, True]).cell)

# kandidat spasial: sel gambut di sekitar sel yang pernah terbakar (pusat sel di dalam poligon gambut)
cd_all = pk.groupby(["i", "j", "year"]).acq_date.nunique().rename("cd").reset_index()
nb = pd.concat([cd_all.assign(i=cd_all.i + di, j=cd_all.j + dj) for di in (-1, 0, 1) for dj in (-1, 0, 1)])
cand = nb[["i", "j"]].drop_duplicates().reset_index(drop=True)
cpts = gpd.GeoDataFrame(cand, geometry=gpd.points_from_xy((cand.j + 0.5) * CELL, (cand.i + 0.5) * CELL), crs=4326)
cin = gpd.sjoin(cpts, peat, predicate="within", how="left")
cin = cin[~cin.index.duplicated()]
inside = cand[cin["index_right"].notna().values]
peat_cand = set(inside.i.astype(str) + "_" + inside.j.astype(str))

def rank_spatial(train_years, excl=frozenset()):
    s = nb[nb.year.isin(train_years)].groupby(["i", "j"]).cd.sum().reset_index()
    s["cell"] = s.i.astype(str) + "_" + s.j.astype(str)
    s = s[s.cell.isin(peat_cand) & ~s.cell.isin(excl)].sort_values(["cd", "cell"], ascending=[False, True])
    return list(s.cell)

def cap(order, per_cell, n, k):
    return per_cell.reindex(order[:k]).fillna(0).sum() / n

def rec(order, per_cell, k):
    return per_cell.index.isin(set(order[:k])).sum() / len(per_cell)

KS = {f: int(round(f * NCELL)) for f in (0.01, 0.05, 0.10)}
rows, boot = [], []
for t in range(2021, LAST + 1):
    train = list(range(2019, t))
    X = static_cells(pk[pk.year.isin(train)])
    te = pk[(pk.year == t) & ~pk.cell.isin(X)].groupby(["cell", "acq_date"]).size().reset_index()
    per_cell = te.value_counts("cell"); n = len(te)
    H = rank_hist(pk[pk.year.isin(train)], X)
    P = rank_prev(pk[pk.year == t - 1], X)
    Pset = set(P)
    G = P + [c for c in H if c not in Pset]
    S = rank_spatial(train, X)
    r = {"test": t, "n_cd": n, "n_cells": len(per_cell), "n_static": len(X), "prev_cells": len(P), "prev_area": len(P) / NCELL,
         "prev_cap_own": cap(P, per_cell, n, len(P)), "hist_cap_at_prev": cap(H, per_cell, n, len(P)),
         "new_share": 1 - per_cell[per_cell.index.isin(set(H))].sum() / n,
         "augoct": pd.to_datetime(te.acq_date).dt.month.isin([8, 9, 10]).mean(),
         "hist_pool_area": len(H) / NCELL}
    for f, k in KS.items():
        r[f"hist_{f}"] = cap(H, per_cell, n, k); r[f"comb_{f}"] = cap(G, per_cell, n, k); r[f"spat_{f}"] = cap(S, per_cell, n, k)
        r[f"prev_{f}"] = cap(P, per_cell, n, min(k, len(P)))
        r[f"rec_hist_{f}"] = rec(H, per_cell, k); r[f"rec_comb_{f}"] = rec(G, per_cell, k); r[f"rec_prev_{f}"] = rec(P, per_cell, min(k, len(P)))
        r[f"lift_hist_{f}"] = r[f"hist_{f}"] / (k / NCELL)
        if f in (0.01, 0.10):
            rr = np.random.default_rng(t); ht = hist_table(pk[pk.year.isin(train)]); ht = ht[~ht.cell.isin(X)]
            tie = [cap(rank_hist_random(ht, rr), per_cell, n, k) for _ in range(200)]
            r[f"tie_mean_{f}"], r[f"tie_min_{f}"], r[f"tie_max_{f}"] = np.mean(tie), np.min(tie), np.max(tie)
    for N in (10, 100):
        r[f"top{N}"] = int((per_cell.reindex(H[:N]).fillna(0) > 0).sum())
    rows.append(r)
    # v8: bootstrap blok per minggu ISO (hari dalam satu episode kebakaran saling berkorelasi)
    sets = {(name, f): set(order[:KS[f]]) for name, order in (("hist", H), ("comb", G)) for f in (0.01, 0.10)}
    sets[("histP", "k")] = set(H[:len(P)]); sets[("prev", "k")] = set(P)  # riwayat vs tahun lalu pada k = |P|
    wk = pd.to_datetime(te.acq_date).dt.isocalendar().week.values
    by_wk = {w: te[wk == w] for w in np.unique(wk)}
    hits = {key: np.array([g.cell.isin(s).sum() for g in by_wk.values()]) for key, s in sets.items()}
    tot = np.array([len(g) for g in by_wk.values()])
    for b in range(1000):
        idx = rng.integers(0, len(tot), len(tot))
        rec_b = {f"{k[0]}_{k[1]}": hits[k][idx].sum() / tot[idx].sum() for k in hits}
        for f in (0.01, 0.10):
            rec_b[f"diff_{f}"] = rec_b[f"comb_{f}"] - rec_b[f"hist_{f}"]  # selisih berpasangan, resampel sama
        rec_b["diffP"] = rec_b["histP_k"] - rec_b["prev_k"]
        boot.append({"test": t, "b": b, "n_weeks": len(tot), **rec_b})

R = pd.DataFrame(rows); B = pd.DataFrame(boot)
R.to_csv(OUTW / "rolling_v9.csv", index=False)
ci = B.drop(columns=['b','n_weeks']).groupby("test").quantile([0.025, 0.975]).unstack()
out = [f"Luas gambut {peat_area_km2:,.0f} km2 (~{NCELL:,.0f} sel); k: " + ", ".join(f"{f:.0%}={k:,}" for f, k in KS.items())]
for _, r in R.iterrows():
    t = int(r.test)
    out.append(f"{t}: sumber statis disaring {int(r.n_static)} sel; sel terbakar uji {int(r.n_cells):,}; sel-hari {int(r.n_cd):,}; sel tahun lalu {int(r.prev_cells):,} ({r.prev_area:.2%} luas): tangkap {r.prev_cap_own:.1%} vs riwayat pada k sama {r.hist_cap_at_prev:.1%}; "
               f"selisih riwayat-tahun lalu pada k sama CI95 {ci.loc[t, ('diffP', 0.025)]*100:+.1f} s.d. {ci.loc[t, ('diffP', 0.975)]*100:+.1f} poin; sel berriwayat {r.hist_pool_area:.1%} luas; "
               f"porsi di sel tanpa riwayat {r.new_share:.1%}; top10 {int(r.top10)}/10, top100 {int(r.top100)}/100")
    for f in KS:
        extra = ""
        if f in (0.01, 0.10):
            extra = (f" [CI95 riwayat {ci.loc[t, (f'hist_{f}', 0.025)]:.1%}-{ci.loc[t, (f'hist_{f}', 0.975)]:.1%};"
                     f" gabungan {ci.loc[t, (f'comb_{f}', 0.025)]:.1%}-{ci.loc[t, (f'comb_{f}', 0.975)]:.1%};"
                     f" selisih gabungan-riwayat {ci.loc[t, (f'diff_{f}', 0.025)]*100:+.1f} s.d. {ci.loc[t, (f'diff_{f}', 0.975)]*100:+.1f} poin; blok mingguan]")
        tie = f" [pemecah seri acak: rata-rata {r[f'tie_mean_{f}']:.1%}, {r[f'tie_min_{f}']:.1%}-{r[f'tie_max_{f}']:.1%}]" if f in (0.01, 0.10) else ""
        out.append(f"   {f:.0%} luas RECALL SEL: riwayat {r[f'rec_hist_{f}']:.1%} | gabungan {r[f'rec_comb_{f}']:.1%} | tahun lalu {r[f'rec_prev_{f}']:.1%}; lift riwayat (sel-hari) {r[f'lift_hist_{f}']:.1f}{tie}")
        out.append(f"   {f:.0%} luas: riwayat {r[f'hist_{f}']:.1%} | gabungan {r[f'comb_{f}']:.1%} | spasial 3x3 {r[f'spat_{f}']:.1%} | tahun lalu (luas nyata {min(KS[f], r.prev_cells)/NCELL:.1%}) {r[f'prev_{f}']:.1%}{extra}")
for f in KS:
    out.append(f"Rata-rata recall sel {f:.0%}: riwayat {R[f'rec_hist_{f}'].mean():.1%}, gabungan {R[f'rec_comb_{f}'].mean():.1%}, tahun lalu {R[f'rec_prev_{f}'].mean():.1%}; riwayat > tahun lalu (dipotong k) pada {(R[f'hist_{f}'] > R[f'prev_{f}']).sum()}/{len(R)} tahun (sel-hari)")
    out.append(f"Rata-rata {f:.0%}: riwayat {R[f'hist_{f}'].mean():.1%}, gabungan {R[f'comb_{f}'].mean():.1%}, spasial {R[f'spat_{f}'].mean():.1%}; "
               f"gabungan > riwayat pada {(R[f'comb_{f}'] > R[f'hist_{f}']).sum()}/{len(R)} tahun; spasial > riwayat {(R[f'spat_{f}'] > R[f'hist_{f}']).sum()}/{len(R)}")
out.append("Porsi sel-hari uji Agustus-Oktober setelah saring statis: " + ", ".join(f"{int(r.test)} {r.augoct:.1%}" for _, r in R.iterrows()))
out.append(f"Porsi sel-hari di sel tanpa riwayat: {R.new_share.min():.1%}-{R.new_share.max():.1%}")
T_EVAL = time.time() - T0 - T_LOAD

# ---- prioritas 2026 (latih 2019-2026), aturan gabungan dan riwayat ----
X26 = static_cells(pk); H26 = rank_hist(pk, X26); P26 = rank_prev(pk[pk.year == LAST], X26)
H26_raw = rank_hist(pk); G26 = P26 + [c for c in H26 if c not in set(P26)]
adm1 = gpd.read_file(SRC / "idn_adm1_simplified.geojson").to_crs(4326)
def cells_gdf(cells, label):
    ij = pd.Series(cells).str.split("_", expand=True).astype(int)
    return gpd.GeoDataFrame({"cell": cells, "kelas": label}, geometry=gpd.points_from_xy((ij[1] + 0.5) * CELL, (ij[0] + 0.5) * CELL), crs=4326)
# aturan riwayat dipakai untuk peta 2026: paling stabil pada 1% luas (lihat hasil uji)
pr = pd.concat([cells_gdf(H26[:KS[0.01]], "1%"), cells_gdf(H26[KS[0.01]:KS[0.10]], "10%")], ignore_index=True)
pr = gpd.sjoin_nearest(pr.to_crs(6933), adm1[["shapeName", "geometry"]].to_crs(6933), how="left").to_crs(4326)
pr = pr[~pr.index.duplicated()]
pr[["cell", "kelas", "shapeName"]].assign(lat=pr.geometry.y, lon=pr.geometry.x).to_csv(OUTW / "prioritas_2027_v9.csv", index=False)
# v8: keluaran untuk pengguna (GeoJSON untuk GIS/web, KML untuk Google Earth)
pr[["cell", "kelas", "shapeName", "geometry"]].to_file(OUTW / "prioritas_v9.geojson", driver="GeoJSON")
kml = ['<?xml version="1.0" encoding="UTF-8"?><kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>Prioritas pemantauan gambut (latih 2019-2026)</name>']
for i, r_ in enumerate(pr[pr.kelas == "1%"].itertuples()):
    kml.append(f"<Placemark><name>{i+1}</name><description>{r_.cell} {r_.shapeName}</description><Point><coordinates>{r_.geometry.x:.4f},{r_.geometry.y:.4f}</coordinates></Point></Placemark>")
kml.append("</Document></kml>")
(OUTW / "prioritas_1persen_v9.kml").write_text(chr(10).join(kml), encoding="utf-8")
tab = pd.crosstab(pr.shapeName, pr.kelas)
tab["top1"] = tab.get("1%", 0); tab["top10"] = tab["top1"] + tab.get("10%", 0)
tab = tab[["top1", "top10"]].sort_values(["top1", "top10"], ascending=False)
tab.to_csv(OUTW / "prioritas_2027_provinsi_v9.csv")
out.append("Prioritas 2027 (aturan riwayat, latih 2019-2026) per provinsi [sel 1% / sel 10%]: " + "; ".join(f"{p} {int(a)}/{int(b)}" for p, (a, b) in tab.iterrows()))
out.append(f"Sumber statis 2027 (latih 2019-2026): {len(X26)} sel; di 1% teratas sebelum saring {len(set(H26_raw[:KS[0.01]]) & X26)}, di 10% {len(set(H26_raw[:KS[0.10]]) & X26)}; dua sel teratas sebelum saring: {H26_raw[:2]}, tersaring: {[c in X26 for c in H26_raw[:2]]}")
out.append(f"Jumlah sel 2027: 1% = {KS[0.01]:,} (~{KS[0.01]*cell_km2:,.0f} km2), 10% = {KS[0.10]:,}; sel terbakar 2026 = {len(P26):,}")
out.append(f"Waktu proses: muat+gabung spasial {T_LOAD:.0f} s, evaluasi+bootstrap {T_EVAL:.0f} s (laptop pengguna)")
assert all(0 <= R[c].max() <= 1 for c in R.columns if c.startswith(("hist_", "comb_", "spat_", "prev_0", "rec_", "tie_")))
assert len(H26) >= KS[0.10] and abs(len(pr) - KS[0.10]) == 0
(OUTW / "hasil_firms_v9.txt").write_text("\n".join(out), encoding="utf-8")
print("\n".join(out))
