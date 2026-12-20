# Your-Favorite-Rasch-Diagnostics---A-Simulation-Study
Code base and data bank for masters thesis by Sebastian Kvist

To reproduce the results presented in the masters thesis “Your Favorite Rasch Diagnostics - A Simulation Study” follow these steps.


Download this repository from GitHub.


Have R installed on your device with the following packages:
ggplot2, patchwork, iarm, TAM, eRm, MASS, remotes, gRm


The gRm package is not available on CRAN and must be downloaded directly from GitHub by running the following command in your R script:
remotes::install_github(“ERRTG/gRm”)


Everything is in this repository. And by that i mean:
The files necessary to generate the simulated data.
The data that I generated myself using those files are here as well. However in all the simulation files a seed is set, which is identical to the one i used, so running the files generating the simulated data will reproduce the simulated data already existing in this repository. 
The R files which produce all the analysis that are included in the thesis.
The R files which produce the graphs from the simulation results
And finally the R files which produced the illustrating graphs in the background material of the thesis are here as well. 
All files are named in fashion that should explain what they contain. 


If you wish to perform the entire analysis yourself here is the order in which the files should be run:
Simulate all the datasets by running the files:
“R/prep_data/simulate_null.R” 
“R/prep_data/sim_LD.module.R” 
“R/prep_data/sim_DIF.module.R” 
“R/prep_data/prep_multidim_test_data_sampling_with_replacement.R”


After this you are free to run any R analysis file. in any of the folders:
“R/DIF”, “R/LD”, “R/noDIF”, “R/noLD”, “R/dimensionality”. But it is very important that your working directory is set to the location of the file you are working with because the files use the base R expression “../..” to drop two folders backwards of the current directory and access the data folders. 


After running the analysis files the results are automatically saved in appropriate named folders. The file “R/present_all_res.R” loads all the produced results from each analysis, visualize them and saves the plots as .png files in the “plot” folder
