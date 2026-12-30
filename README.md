This work replicates a published study[^1] that longitudinally tracks patients who become resistant to anti-EGFR treatment, isolating variants in known genes detected in tumor/liquid biopsy. 

## Background

### anti-EGFR treatment and tumor resistance

Treatment resistance emerges through positive selection of mutations in the pathways targeted by a therapeutic agent. An example is the epidermal growth factor receptor (EGFR) accumulating a mutation that results in constitutive activation, while anti-EGFR treatment is meant to interrupt signaling in that pathway. 

## Approach

To track the progression of resistance to treatment, the authors in Lim et al. (2021)[^1] use circulating tumor DNA to detect changes in the patients' tumor genotype, using somatic controls and multiple time points of liquid biopsy. 

### Workflow 

This nextflow pipeline [(see flowchart)](reports/flowchart.pdf) calls variants on Illumina reads, and has modifications to track mutations in tumor biopsies after Lim et al. (2021)[^1], 
which follows patients with colorectal cancer who become resistant to anti-EGFR treatment.

### Features

* Branching/converging workflow compares PBMC control with cfDNA in timecourse
* HPC configuration (SLURM) scales to 1000s of samples
* Checks SNPs for select loci (targeted sequencing)
* Compares varscan and lofreq variant callers

### Results

* Biopsy resistance mutations confirmed
* Acquired resistance mutations tentative - acquired resistance mutations partially reproduced — parameter sensitivity under investigation
* KRAS, MAP2K1, TP53 searched

## Replication Assessment

Although variants at high allele frequency were found in biopsy samples, the acquired resistance sites listed in the authors' published table were not confirmed. The implemented pipeline offers several points of scrutiny to explore the cause, particularly in terms of coverage at the regions of interest for the indicated patients.  The results may be parameter sensitive, and a more in-depth analysis of the authors' workflow may reveal important thresholding decisions.  [A full report of the comparison was generated here.](./overall_summary.txt).

## Coding agent support

This workflow was implemented by Claude code Sonnet 5, tailored to the Alpine High-Performance Computing resource at the University of Colorado Boulder. The agent was most helpful in providing Nextflow pipeline construction and evaluation of the outcomes at various stages.

Alpine is jointly funded by the University of Colorado Boulder, the University of Colorado Anschutz, Colorado State University, and the National Science Foundation (award 2201538).[^2]

[^1]: Circulating tumor DNA sequencing in colorectal cancer patients treated with first-line chemotherapy with anti-EGFR. [Scientific Reports volume 11, Article number: 16333 (2021) ](https://www.nature.com/articles/s41598-021-95345-4)
[^2]: University of Colorado Boulder Research Computing. (2023). Alpine. University of Colorado Boulder. https://doi.org/10.25811/k3w6-pk81
