<img src="https://github.com/eshin21/drippy/blob/main/Thesis%20Writing%20and%20Presentations/drippy-logo-transparent.png" width="350">

A repository to find <ins>**d**</ins>irect <ins>**r**</ins>epeats and <ins>**i**</ins>nverted <ins>**p**</ins>atterns in genomic data with <ins>**py**</ins>thon.

## Who and Why

* **Bioinformaticians** can use this toolset to further assess which candidate motifs reported by discovery tools like MEME are more likely to be true transcriptor factor-binding motifs, chiefly by evaluating presence of direct (e.g., GTTA...GTTA) and inverted repeat patterns (e.g., TAAC...GTTA).
* Provides a data pipeline that visualizes and statistically scores discovered groups of candidate motifs.
* Sample visual:

<img src="https://github.com/eshin21/drippy/blob/main/CollecTF_Output_Reports/MinLength_Threshold_OUTPUT_REPORT/images/D5ALN0_Rhodobacter_capsulatus_SB_1003_direct_matrix.png" width="400">

## Why can't I just use Claude/ChatGPT/Gemini for this?

* The benefit of `drippy` is the deterministic and explainable nature of the pipeline founded on basic statistics and information theory principles, providing confidence that candidates were found objectively and consistently rather than with a black-box system.
* During testing rounds, LLMs were observed to leverage outside contextual knowledge (i.e., searching the internet for species- or family-related information) to perform biased classifications rather than using a consistent toolset.
* It's free of charge to use entirely locally, and it's computationally cheap. 


## Quick Start Guide

All relevant core functions are located in `drippy.py`. All other scripts in this repository are for generating reports and collating results across multiple observations.

**Starting Input:** .fas or .xml files, basically anything that can be converted into `Bio.motif` objects.

**Key function 1: `detect_patterns`**
- Orchestrates .fas or .xml import, processing into matrix, scoring, and visualization of detected repeat patterns.
- Key attributes for extraction: pval, metrics, found inverted/direct repeat candidates, plots (histogram, matrix, bootstrapping)

**Sample usage**:

```python
    res = detect_patterns(
        import_filepath = f"IMPORTS/simple_motif.fasta", 
        export_filepath = f"OLD/simple.xlsx",
        direction = "direct", # which type of pattern to detect (inverse or direct)
        metric = 'PIC-JSD', # evaluation metric
        threshold_percentile = 90, # bootstrap significance threshold 
        min_threshold_percentile=10,
        min_length=2, # length of motif candidate
        fallback=True, # True for automatic decrement of bootstrap percentile threshold
        plot_title = f"Simple Example", # base title for plots 
        bootstrap_iterations = 5000
        )
    
    # Accessing visualizations 

    res.plots['histogram']
    res.plots['matrix']
    res.plots['bootstrap']
```

**Key function 2: `check_output`**
- Evaluates and collates results into table mapped back onto the genome, displaying found candidates, genomic sequences, and p-values

**Sample usage**:

```python
       check_output(res, direction='direct')
```

