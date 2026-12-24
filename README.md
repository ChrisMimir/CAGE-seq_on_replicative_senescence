# CAGE-seq_replicative_senescence
Scripts for the publication of CAGE‑seq

Please install all required packages and change the data directory to your own data location before running the scripts.

To reproduce most of the figures, please run CAGE-seq_Analysis.R first. After that, you can reproduce Extended_fig.R and chip_analysis.R in the same environment.

The processed ChIP‑seq data used in chip_analysis.R can be downloaded from this repository: diff_sites_final_c3.0_cond1.bed and diff_sites_final_c3.0_cond2.bed. You may also generate them using the commands provided in MACS3_ChIP-seq.txt.

human_TE_TSS.txt is required for the transposable element analysis (Extended Data Fig. S2b).

To reproduce Figure 3A, 3B and Extended Data Figure 3C, 3D, please run diff_puffin.ipynb.

To reproduce Figure 4F, it is recommended to run GTExV10_aging.R in a separate environment.

To reproduce Figure 4A, 4B, please run CAGE_to_ANANSE.R in a separate environment, and then execute run_ananse.sh in the terminal. For details, please refer to the ANANSE user manual:
https://anansepy.readthedocs.io/en/master/

To reproduce Figure S6D, S6E, please run SP1_MassSpectrometry.R.




