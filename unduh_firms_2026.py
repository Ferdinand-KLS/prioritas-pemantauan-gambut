"""Unduh titik panas VIIRS S-NPP 2026 lewat FIRMS Area API, potong ke daratan Indonesia.
Arsip tahunan negara untuk 2026 belum tersedia (Desember 2026), jadi dipakai:
  VIIRS_SNPP_SP  (standar)  1 Jan - 31 Agu 2026
  VIIRS_SNPP_NRT (near real-time) 1 Sep - tanggal NRT terakhir
NRT tidak punya kolom `type`; baris NRT diberi type=0 dan kolom source='NRT'.
Kunci API dibaca dari variabel lingkungan FIRMS_MAP_KEY (jangan ditulis di berkas).
Jalankan: FIRMS_MAP_KEY=... uv run --with geopandas --with pyogrio python unduh_firms_2026.py
"""
import io, os, time, datetime as dt
import pandas as pd, geopandas as gpd, requests
from pathlib import Path

KEY = os.environ["FIRMS_MAP_KEY"]
SRC = Path(os.environ["DATA_DIR"]) if "DATA_DIR" in os.environ else Path(__file__).parent.parent / "GEAR_UP" / "data"
BBOX = "94,-11.5,142,6.5"
API = "https://firms.modaps.eosdis.nasa.gov/api"

avail = pd.read_csv(io.StringIO(requests.get(f"{API}/data_availability/csv/{KEY}/all", timeout=60).text))
avail = avail.set_index("data_id")
sp_end = pd.Timestamp(avail.loc["VIIRS_SNPP_SP", "max_date"])
nrt_end = pd.Timestamp(avail.loc["VIIRS_SNPP_NRT", "max_date"])

def fetch(source, start, end):
    out, d = [], start
    while d <= end:
        n = min(5, (end - d).days + 1)  # API: maksimal 5 hari per permintaan
        url = f"{API}/area/csv/{KEY}/{source}/{BBOX}/{n}/{d:%Y-%m-%d}"
        for attempt in range(4):
            r = requests.get(url, timeout=120)
            if r.ok and r.text.startswith("latitude"):
                break
            time.sleep(10 * (attempt + 1))
        else:
            raise RuntimeError(f"gagal {source} {d:%Y-%m-%d}: {r.status_code} {r.text[:200]}")
        df = pd.read_csv(io.StringIO(r.text))
        if len(df):
            out.append(df)
        d += dt.timedelta(days=n)
    return pd.concat(out, ignore_index=True)

sp = fetch("VIIRS_SNPP_SP", pd.Timestamp("2026-01-01"), sp_end); sp["source"] = "SP"
nrt = fetch("VIIRS_SNPP_NRT", sp_end + pd.Timedelta(days=1), nrt_end); nrt["source"] = "NRT"; nrt["type"] = 0
df = pd.concat([sp, nrt], ignore_index=True)
df = df[(df.acq_date >= "2026-01-01") & (df.acq_date <= f"{nrt_end:%Y-%m-%d}")]

idn = gpd.read_file(SRC / "idn_adm0_simplified.geojson").to_crs(4326)
pts = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.longitude, df.latitude), crs=4326)
inside = gpd.sjoin(pts, idn[["geometry"]], predicate="within", how="inner").index.unique()
df = df.loc[inside].drop_duplicates()
df.to_csv(SRC / "viirs-snpp_2026_Indonesia.csv", index=False)
print(f"SP s.d. {sp_end:%Y-%m-%d}, NRT s.d. {nrt_end:%Y-%m-%d}; baris Indonesia: {len(df):,} (SP {int((df.source=='SP').sum()):,}, NRT {int((df.source=='NRT').sum()):,})")
assert df.acq_date.min() >= "2026-01-01" and set(df.source) == {"SP", "NRT"}
