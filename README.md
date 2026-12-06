# Prioritas pemantauan kebakaran gambut dari riwayat titik panas VIIRS

Alur kerja terbuka untuk memilih lokasi sensor dan rute patroli kebakaran di lahan gambut Indonesia.
Lahan gambut dibagi menjadi sel 0,01° (sekitar 1,1 km). Setiap sel diberi peringkat menurut riwayat
titik panas VIIRS S-NPP 375 m (NASA FIRMS). Peringkat diuji lintas tahun pada 2021–2026.

## Hasil siap pakai (`data/`)

| Berkas | Isi |
|---|---|
| `prioritas_2027_v9.csv` | 12.046 sel prioritas 2027 (kode sel, kelas `1%`/`10%`, provinsi, lintang, bujur) |
| `prioritas_v9.geojson` | Sel yang sama sebagai poligon, untuk QGIS atau peta web |
| `prioritas_1persen_v9.kml` | 1.205 sel teratas (1% luas gambut), langsung dibuka di Google Earth |
| `prioritas_2027_provinsi_v9.csv` | Jumlah sel prioritas per provinsi |
| `rolling_v9.csv`, `hasil_firms_v9.txt` | Hasil uji lintas tahun 2021–2026 |
| `gambar*.png` | Gambar alur, deteksi tahunan, uji lintas tahun, dan peta |

Nama provinsi mengikuti geoBoundaries ADM1 versi 2017 (berbahasa Inggris, sebelum pemekaran Papua).
Data 2026 berakhir 2 November 2026; September–November memakai produk NRT yang tidak punya kolom `type`.

## Menjalankan ulang

1. Siapkan folder data (`DATA_DIR`) berisi:
   - `viirs-snpp_<tahun>_Indonesia.csv` untuk 2019–2025, dari arsip negara FIRMS: https://firms.modaps.eosdis.nasa.gov/country/
   - `peatmap/asia/Asia/SEA_Peatland.shp` (PEATMAP, Xu dkk. 2018)
   - `idn_adm0_simplified.geojson` dan `idn_adm1_simplified.geojson` (geoBoundaries IDN, https://www.geoboundaries.org/)
2. Unduh data 2026 lewat FIRMS Area API. Kunci API (MAP_KEY) dibaca dari variabel lingkungan dan tidak disimpan di berkas:
   ```
   FIRMS_MAP_KEY=<kunci anda> DATA_DIR=<folder data> uv run --with geopandas --with pyogrio --with requests python unduh_firms_2026.py
   ```
3. Jalankan analisis, ringkasan 2026, dan gambar:
   ```
   DATA_DIR=<folder data> uv run --with geopandas --with pyogrio --with matplotlib python analisis_firms_v9.py
   DATA_DIR=<folder data> uv run --with geopandas --with pyogrio python gambaran_2026.py
   DATA_DIR=<folder data> uv run --with geopandas --with pyogrio --with matplotlib python fig_v9.py
   ```
   Analisis selesai dalam sekitar tiga menit di laptop. Uji kepekaan sumber statis: `NIGHT=0.7 SUF=n70`, `MONTHS=12 SUF=m12`, dst.

`data/hasil_firms_v5.txt` memuat jumlah deteksi per tahun 2019–2025 yang dipakai Gambar deteksi tahunan.

## Batasan

- Hanya kebakaran yang terlihat satelit VIIRS yang dihitung.
- Sekitar sepertiga sampai separuh kebakaran tiap tahun terjadi di sel tanpa riwayat; daftar ini melengkapi, bukan menggantikan, pemantauan satelit.
- Penyaringan sumber panas statis (pabrik) bersifat heuristik.

## Lisensi

Kode: MIT (`LICENSE`). Berkas hasil di `data/`: CC BY 4.0. Hasil ini turunan dari NASA FIRMS, PEATMAP, dan geoBoundaries; ikuti juga ketentuan sumber-sumber itu.
