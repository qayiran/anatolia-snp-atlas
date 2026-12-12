# Anatolia SNP Atlas (Kars et al. 2021)

Interactive static web atlas visualizing allele, diploid genotype (e.g., `T;T`), and carrier frequency distributions across Türkiye for all **773 WGS-derived samples** and **1,516,841 GRCh37 autosomal SNPs** from Kars et al. 2021 (*PNAS*).

**Live site:** https://qayiran.github.io/anatolia-snp-atlas/

## How it runs statically on GitHub Pages
- No backend server or Git LFS is required (~116 MiB total, largest file 21 MiB).
- Genotypes (`1,510,124` biallelic, `6,717` monomorphic, 0 missing calls) are losslessly packed into raw-deflate 128-SNP blocks across `data/gt_0.bin`–`data/gt_4.bin` (`88.5 MB` total) with a `93 KB` block directory (`data/gt_dir.bin`).
- `rsID` (`data/rs_idx.bin`) and `chr:pos` (`data/pos_idx.bin`) lookup indexes are block-compressed and binary-searched client-side using HTTP `Range` requests (~13 KB transferred per SNP query) and the browser's native `DecompressionStream('deflate-raw')`.

## Features
- Search any of the 1,516,841 SNPs by `rsID` (with prefix autocomplete) or GRCh37 position/window (`5:25967703`, `chr5:25900000-26000000`).
- Switch between **Single Allele**, **Genotype**, and **Carrier** frequencies with exact Hardy-Weinberg test *p*-values.
- **Polygenic (27) mode:** Explore 27 genome-wide polygenic scores across **5 categories** (`Physical`, `Coloration & Appearance`, `Cognitive & Education`, `Personality`, `Psychiatric & Behavioral`), including exact 6-SNP HIrisPlex-S eye-color probabilities, hair/skin pigmentation breakdown bars, Raw Z vs Shrunk (*r*·*z*) scales, and top-10 G25 ancestry residualization.
- Four offline Albers Equal-Area Conic map modes: **Smooth IDW** Gaussian kernel clipped to Türkiye, **6 Kars macro-regions** (`TR-B/W/N/C/S/E`), **7 official geographic regions**, and **81 provinces**, plus optional **Broader ancestral framing** (+Balkans, Crimea, Caucasus, Levant, Cyprus).
- Filter by placement basis (`All`, `No Mixed`, `TR-X Only`), macro-region, genetic group, sex, placement confidence, and first-degree relatives.
- Inspect any sample for its 27-trait polygenic profile, top 8 Moriopoulos 2026 scaled G25 distances, top 5 exact 2-way G25 oracles, haplogroups, Dodecad-K12b admixture, and G25 coordinate copy.
- Export the current map as **PNG** or filtered per-sample calls / polygenic scores as **CSV**.

## Data Sources & Attribution
- **Original study:** Kars et al. 2021 (*The genetic structure of the Turkish population reveals high levels of variation and admixture*, PNAS). Please cite the original study when using this data.
- **23andMe dataset & G25 coordinates:** [`Alet2021/Kars_Al_Et_23andme`](https://huggingface.co/datasets/Alet2021/Kars_Al_Et_23andme) / [Kars et al. 2021 static explorer](https://alet2021-kars-2021.static.hf.space).
- **Sample metadata & group labels:** Casper sample sheet ([casperhub.dev](https://casperhub.dev)).
- **G25 modern reference averages (used for distances & 2-way oracles):** Moriopoulos Collection 2026 — Moderns Only (No Sims).
- **Map boundaries:** `cihadturhan/tr-geojson` (81 Turkish provinces) and Natural Earth 1:50m country outlines.
