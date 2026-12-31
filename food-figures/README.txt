Food policy | Figures 4, 5 and S6

Download both Python scripts and all four CSV files to the same folder.
Open a terminal in that folder and run the following commands.

    python3 -m pip install numpy matplotlib
    python3 figure4.py
    python3 figures5_S6.py

The scripts write fig4.pdf, fig5.pdf and figS6.pdf to that folder. Running
them again replaces those files. We used Python 3.12.16, NumPy 2.6.0 and
Matplotlib 3.11.2. Other versions may change the appearance of the figures.

These scripts draw the figures from saved estimates. They do not fit the
GLLVMs or repeat the parametric bootstrap.

Figure 4. Each row in article-scores.csv gives one article's scores on the
three rotated latent variables. The 227 rows have no article identifiers.
In adjusted.csv, LV_2_4, for example, gives the loading of item 4 on LV2.
The scores and loadings use the same varimax rotation.

Figure 5. The GLLVM accounts for publication year. In adjusted.csv, rho_1_3
gives the latent-response correlation between items 1 and 3, and h2_1 gives
the communality of item 1. Item numbers follow Figure 4A. The terms with_2018
and without_2018 give the estimated percentages of articles coded for
greenhouse-gas emissions among articles with and without the animal-source
food code in 2018. The other years follow the same convention.

For the observed percentages in Figure 5C, divide emissions by articles
in each row of observed.csv and multiply by 100. The column animal_source_food
indicates whether the article had the food code (1) or lacked it (0).
Only the six years shown in the plot are included.

Figure S6. unadjusted.csv gives the 55 correlations from the GLLVM fitted
without publication year. The item numbers are the same as in Figure 5.

In both files of estimates, lower and upper are the 2.5th and 97.5th
percentiles from 1,000 parametric bootstrap replicates.
