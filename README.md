<img src="https://github.com/eshin21/drippy/blob/main/Presentations/drippy-logo-transparent.png" width="350">

A repository to detect <ins>**d**</ins>irect <ins>**r**</ins>epeats and <ins>**i**</ins>nverted <ins>**p**</ins>atterns with <ins>**py**</ins>thon.

## Who and Why

* Bioinformaticians can use this toolset to further assess which candidate motifs reported by discovery tools like MEME are more likely to be true TF-binding motifs.
* Provides a data pipeline that visualizes and statistically scores discovered groups of candidate motifs.
* Sample visual:

<img src="https://github.com/eshin21/drippy/blob/main/CollecTF_Output_Reports/MinLength_Threshold_OUTPUT_REPORT/images/D5ALN0_Rhodobacter_capsulatus_SB_1003_direct_matrix.png" width="400">


## Quick Start Guide

**Starting Input:** .fas or .xml files, basically anything that can be converted into `Bio.motif` objects.

**Key function: `detect_patterns`**
- Orchestrates .fas or .xml import, processing into matrix, scoring, and visualization of detected repeat patterns.
- Key attributes for extraction: pval, metrics, found inverted/direct repeat candidates, plots (histogram, matrix, bootstrapping)

        
