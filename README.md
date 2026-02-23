# Tandem Multi-Omics Analysis

This repository contains the code and documentation for the study 
**"Atopic dermatitis flare and resolution examined through daily multi-omics"**, submitted for consideration 
by Nature Communications in January 2025. The study integrates multi-omics data to explore 
the molecular mechanisms underlying atopic dermatitis (AD) flares and treatment responses.

## Authors

†Blaine G. Fritz¹, †Iben Frier Ruge², Amalie Thorsti Møller Rønnstad², Lene Bay¹,  
Sanja Kezic³, Ivone Jakasa⁴, Lars Juhl Jensen⁵,⁷, Søren Brunak⁶,⁷,  
Simon Rasmussen⁷, Alan D. Irvine⁸, Kamilla Kjærgaard Munk¹⁰,  
Sine Reker Hadrup¹⁰, Simon Francis Thomsen²,¹¹, Jacob P. Thyssen²*,  
Thomas Bjarnsholt¹,⁹*

¹ Department of Immunology and Microbiology, University of Copenhagen, Copenhagen, Denmark, 2200.  
² Department of Dermatology, Bispebjerg Hospital, Copenhagen, Denmark, 2400.  
³ Laboratory for Department of Public and Occupational Health, Amsterdam Public Research Health Institute, Amsterdam, the Netherlands, 1105.  
⁴ Laboratory for Analytical Chemistry, Faculty of Food Technology and Biotechnology, University of Zagreb, Zagreb, Croatia, HR-10000.  
⁵ ZS Associates, Kongens Lyngby, Denmark, 2800.  
⁶ Department of Public Health, University of Copenhagen, Copenhagen, Denmark, 1353.  
⁷ Novo Nordisk Center for Protein Research, University of Copenhagen, Copenhagen, Denmark, 2200.  
⁸ Department of Clinical Medicine, Trinity College Dublin, Dublin, Ireland, D02 PN40.  
⁹ Department of Clinical Microbiology, University of Copenhagen, Copenhagen, Denmark, 2200.  
¹⁰ Department of Health Technology, Technical University of Denmark, Kongens Lyngby, Denmark, 2800.  
¹¹ Department of Biomedical Sciences, University of Copenhagen, Copenhagen, Denmark, 2200.  

*Shared Corresponding and last author(s). E-mail(s): jacob.pontoppidan.thyssen@regionh.dk; tbjarnsholt@sund.ku.dk  
†Shared first-author position.

## Repository Structure

The repository is organized as follows:

- **data/**: Raw and preprocessed data files used in the analysis.
  - `20240522_AllGenes.csv`, `count_matrix.tsv`, etc.
  - Subfolders for specific data types (e.g., `mixcr/`).

- **doc/**: Documentation and manuscript files.
  - `Tandem_Article/`: Contains the R Markdown file for the manuscript (`Tandem_Article.Rmd`) and supplementary files.

- **results/**: Generated data, figures, and RDS files.
  - `generated_data/`: Preprocessed datasets.
  - `generated_figures/`: Figures for the manuscript.
  - `generated_rds/`: RDS files for intermediate results.

- **scratch/**: Temporary files and exploratory scripts.

- **scripts/**: R scripts for data preprocessing and analysis.
  - `00_config.R`: Configuration file for setting up the environment.
  - `00_RunAllAnalysis.R`: Master script to run all analyses.
  - `analysis/`: Scripts for specific analyses (e.g., `Cytokine_Analysis.R`, `Microbiome_Analysis.R`).

## Note on GDPR sensitive data 

The data used to generate the data for the manuscript is GDPR-sensitive and this cannot 
be made publically available. To allow for the reproduction of this analysis and associated figures, 
the scripts in this repository use de-identified data (when possible) and summarized results 
(for example, means across participants per day) not relating to specific patients are used. 
The code for generating the full analysis is also included. The data required to generate this analysis 
is available after request and only with the appropriate legal and ethical permissions for 
data sharing. Please contact the corresponding authors for further information. 

## Requirements

To reproduce the figures in the manuscript (and also the main manuscript itself), you need the following:

- **R version**: 4.x or higher
- **R packages**:
  - `tidyverse`
  - `kableExtra`
  - `parameters`
  - `scales`
  - `bookdown`
  - `officedown` (optional, for Word output)

## Usage

1. Clone the repository:
   ```bash
   git clone https://github.com/your-username/Tandem_MultiOmics.git
   cd Tandem_MultiOmics
   ```

2. In R, run the master script to preprocess data and generate results:
   ```r
   source("scripts/00_RunAllAnalysis.R")
   ```
## License

This analysis is licensed under the MIT License. See the `LICENSE` file for details.

## Contact

For questions or issues regarding the scripts and data analysis, please contact [Blaine Fritz](mailto:bgfritz@sund.ku.dk) or open an issue.