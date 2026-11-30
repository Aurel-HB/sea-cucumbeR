# this code realised the adjustement point process models to test the impact of 
# substrate as covariate on the 61 point patterns from the 2025 survey

### ### ### ### ###
#Load packages ####
### ### ### ### ###
library(here)
library(sf)
library(spatstat)
library(spatstat.model)
library(dplyr)
library(ggplot2)
library(ggspatial)
library(fields)


### ### ### ###
#Load data ####
### ### ### ###
list_PPP <- readRDS(paste(
  here(),"/via3_data_exploration/Data/processed/list_PPP_tuyau_2025.rds",
  sep=""))

list_substrate <- readRDS(paste(
  here(),"/via3_data_exploration/Data/substrat/list_substrate_2025.rds",
  sep=""))

data_substrate <- readRDS(paste(
  here(),"/via3_data_exploration/Data/substrat/data_substrat_2025.rds",
  sep=""))

### ### ### ###
#Analysis  ####
### ### ### ###

## Step AIC and IHP ####
list_IHP <- list()
for (stn in unique(data_substrate$station)){
  PPP <- list_PPP[[as.character(stn)]]
  im_sub <- list_substrate[[as.character(stn)]]
  
  if(length(levels(im_sub[["v"]]))>1){
    totfit <- ppm(PPP ~ polynom(x,y,2)+substrate,
                  covariates = list(substrate = im_sub))
    goodfit <- step(totfit, trace = 0)
    
    list_IHP[[as.character(stn)]] <- goodfit
  } else {
    list_IHP[[as.character(stn)]] <- "No substrate effect"
  }
}
