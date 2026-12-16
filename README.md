# A Proof of Concept for Incorporating *Salmonella* Concentration as a Performance Metric for Poultry Performance Standards

## Overview
*Salmonella* prevalence in poultry products has decreased since the United States Department of Agriculture's Food Safety and Inspection Service implemented prevalence-based performance standards. However, much human salmonellosis is still attributed to poultry, with higher public health risk associated with higher concentration contamination. This study proposes logic for incorporating concentration metrics into poultry *Salmonella* performance standards to incentivize reduction of more risky, high-concentration contamination. Under the conceptual concentration-based performance standards, an establishment is: Category 1 when *Salmonella* prevalence does not exceed a threshold and no samples exceed a high-concentration threshold in a 52-week window; Category 2 when *Salmonella* prevalence exceeds a threshold and no samples exceed a high-concentration threshold; and Category 3 when one or more samples exceed a high-concentration threshold. To explore if such a standard could plausibly protect public health, we assumed a simple industry response and used a published risk assessment to estimate potential public health gains. We calculate establishment categorizations under this concentration-based performance standard, using FSIS laboratory sampling data from 2024 to 2025 for chicken parts. We assumed industry performance improvement by shrinking the standard deviation in *Salmonella* concentration to halve the proportion of Category 3 establishments. Risk assessment estimates an approximate 50% decrease in salmonellosis risk from this response. This study provides a proof-of-concept for incorporating concentration into *Salmonella* performance standards and evaluating potential public health benefits. Future studies are needed to explore a wider range of thresholds with more sophisticated models of industry response to explore more effective concentration-based performance standards for raw poultry. 

## Usage
### Setup
- **Raw data** was extracted from USDA-FSIS HACCP verification from [FSIS Laboratory Sampling Data Webpage](https://www.fsis.usda.gov/news-events/publications/raw-poultry-sampling) accessed April, 2026. Raw data used in this study can be found [here](./Raw%20Data). 
- [analysis](/analysis) include the code for categorizing establishments under different [performance standards](/analysis/performance_stds_categorization.Rmd), [distribution fitting](analysis/fitting_distribution.Rmd), and quantitative microbial risk assessment [(QMRA)](analysis/QMRA.Rmd).


### Running
Please refer to the annotations in Rmd files to run the code. 


## Authors
You can view the list of authors in the [AUTHORS](/AUTHORS) file.

## Contact
Corresponding author: Matthew J. Stasiewicz<br>
103 Agricultural Bioprocess Lab<br>
1302 W. Pennsylvania<br>
Urbana, IL, 1361801<br>
USA<br>
+1-217-265-0963<br>
[mstasie@illinois.edu](mailto:mstasie@illinois.edu)

## Citation
Yiyi Li, Jungeun Lee, Matthew J. Stasiewicz, A proof of concept for incorporating Salmonella concentration as a performance metric for poultry performance standards,
Food Control, Volume 195, 2027, 112840, ISSN 0956-7135, https://doi.org/10.1016/j.foodcont.2026.112840.

## License
This project's code is licensed under the GNU General Public License v3.0 and dataset is licensed the Creative Commons Attribution Share Alike 4.0 International license. Please see the [LICENSE.code](/LICENSE.code) and [LICENSE.dataset](/LICENSE.dataset) files for details.


## Funding
This study was supported by a US Poultry and Egg Association Project #760: “Evaluating Potential Public Health Impacts of Level-based Salmonella Performance Standards for Poultry Products.” This work was also supported by the Jonathan Baldwin Turner Fellowship, awarded to Yiyi Li, from the College of Agricultural, Consumer and Environmental Sciences at the University of Illinois Urbana-Champaign. 
