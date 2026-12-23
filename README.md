# MSIanalyzer Web App

This Streamlit web interface runs MSIanalyzer on user-uploaded FASTQ files. It has two tabs:

- **MSI (Bethesda panel)**: BAT25, BAT26, D2S123, D5S346 and D17S250, with engine v1.
- **EMAST and your own markers**: D20S82, D20S85, D9S242, MYCL1, D8S321, or a marker that you describe with its primers,
  repeat unit (2 to 6 bases) and reference sequence, with engine v2. It has only been tested on synthetic reads.

The menu "Examples" runs one example for MSI (BAT25, two samples) and two for EMAST (tumor and normal, one sample) without
uploading anything.

Link: 

https://msianalyzer-web-app-tzhai.streamlit.app/ 

## Usage

1. Choose a tab and a marker.
2. Select options for your analysis.
3. Upload your FASTQ(s).
4. Click “Run analysis” (MSI) or “Measure the reads” (EMAST).

Outputs are presented for download.

## Dev

This repo contains:

- `app.py` — the Streamlit app with the MSI tab
- `emast_page.py` — the EMAST tab. It needs MSIanalyzer 2.0.0 or newer
- `look.py` — how the pages look: style sheet, picture of the PCR product, chart of lengths. It does not change an analysis
- `.streamlit/config.toml` — colours (light and dark) and fonts
- `msi_example/` — the reads of the MSI example, copied from the folder `examples/` of MSIanalyzer
- `emast_marker.json` and `emast/` — EMAST markers, reference sequences and synthetic example reads, copied from the folder
  `examples/` of MSIanalyzer
- `requirements.txt` — Python deps
- `packages.txt` — system deps for minimap2 & samtools
- hg38 reference files for pileup plot. 
