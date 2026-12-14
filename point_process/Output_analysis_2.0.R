# This code analyse the output from the script Point_Process_Modelling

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
library(FactoMineR)
library(factoextra)
library(gridExtra)
library(RColorBrewer)
library(colorspace)
library(purrr)
library(tibble)

### ### ### ###
#Load data ####
### ### ### ###
list_PPP <- readRDS(paste(
  here(),"/via3_data_exploration/Data/processed/list_PPP_tuyau_2025.rds",
  sep=""))

scoring_tot <- readRDS(paste(
  here(),"/point_process/Output/scoring_tot.rds",sep=""))

residual_tot <- readRDS(paste(
  here(),"/point_process/Output/residual_tot.rds",sep=""))

smoothed_residuals_raw <- readRDS(
  paste(here(),"/point_process/Output/smoothed_residuals.rds",sep=""))

process_list <- readRDS(paste(
  here(),"/point_process/Output/process_list.rds",sep=""))

nsim_valid_LGCP <- readRDS(paste(
  here(),"/point_process/Output/nsim_valid_LGCP.rds",sep=""))

### ### ### ### ### ###
# Prepare data ####
### ### ### ### ### ###
metrics <- scoring_tot %>% 
  mutate(cor.coef = as.numeric(residual_tot$cor.coef)) %>%
  mutate(lm.coef = as.numeric(residual_tot$lm.coef)) %>%
  mutate(p_value_envelope = as.numeric(residual_tot$p_value_envelope))

plot_PPP <- function(PPP){
  ggplot(data = data.frame(V1 = as.numeric(PPP$x),
                           V2 = as.numeric(PPP$y),
                           name = rep("PPP",PPP$n)))+
    geom_point(aes(x=V1,y=V2),color="black")+
    ylab("")+xlab("")+
    theme(#axis.ticks = element_blank(),
      #axis.text = element_blank()
    )
}

### ### ### ###
#Analysis  ####
### ### ### ###

### ### ###
## IHP ####
### ### ###
ihP_process_list <- list()
for (name in names(process_list)){
  if (substr(name,start = 5, stop = 7) == "ihP"){
    ihP_process_list[[name]] <- process_list[[name]]
  }
}
rm(name)


ihP_model_caract <- data.frame()
for (i in 1:length(ihP_process_list)){
  ihP_model_caract <- rbind(ihP_model_caract,
                            data.frame(
                              stn = substr(names(ihP_process_list[i]),start = 9,
                                           stop = 11),
                              model = "ihP",
                              formula = deparse(
                                ihP_process_list[[i]][["trend"]][[2]])
                            )
  )
}
rm(i)

ihP_model_caract <- merge(ihP_model_caract, metrics %>% filter(model == "ihP"),
                          by.x = c("stn","model"), by.y = c("STN","model"))

# check station that not pass the envelope test
ihP_model_caract <- ihP_model_caract %>% 
  mutate(residual_check = ifelse(p_value_envelope > 0.025, FALSE, TRUE))

print(nrow(ihP_model_caract %>% filter(residual_check==TRUE)))
print(ihP_model_caract %>% filter(formula=="1"))


### ### ###
## LGCP ####
### ### ###
LGCP_process_list <- list()
for (name in names(process_list)){
  if (substr(name,start = 5, stop = 8) == "LGCP"){
    LGCP_process_list[[name]] <- process_list[[name]]
  }
}
rm(name)

extract_kppm <- function(f, nm) {
  s <- summary(f)
  mp <- f$modelpar             # var, scale (sometimes nu if estimated)
  cm <- f$covmodel              # list: model, margs (contain nu fixed)
  
  # because mu is somtimes image and not numeric
  mu_val <- f$mu
  mean_logint <- if (is.im(mu_val)) {
    mean(mu_val, na.rm = TRUE)      # spatial mean of log-intensity
  } else {
    as.numeric(mu_val)
  }
  return(
    tibble(
      pattern      = nm,
      n_points     = npoints(f$X),
      intercept    = coef(f)[["(Intercept)"]],
      slope_y      = coef(f)[["y"]],
      var          = unname(mp["sigma2"]),
      scale        = unname(mp["alpha"]),
      nu           = if (!is.null(cm$margs$nu)) cm$margs$nu else NA_real_,
      mean_logint  = mean_logint,                     # mean of log-field
      method       = f$Fit$method,              # "mincon", "clik2", "palm"...
      covmodel     = cm$model,
      long_window  = diameter(f$X$window),
      scale_ratio  = scale / long_window
    ))
}

LGCP_model_caract <- data.frame()
for (i in 1:length(LGCP_process_list)){
  LGCP_model_caract <- rbind(LGCP_model_caract,
               extract_kppm(
                 LGCP_process_list[[i]],
                 names(LGCP_process_list[i])
               ))
}
rm(i)

LGCP_model_caract <- cbind(LGCP_model_caract, metrics %>% filter(model == "LGCP"))

# check station that not pass the envelope test
# as some simulations have not be taking account for LGCP,
# we adapt the p_value filter to this particular case
nsim_valid_LGCP$test_value <- 1/(nsim_valid_LGCP$nsim_valid+1)
residual_LGCP <- residual_LGCP %>% filter(p_value_envelope <= test_value)

LGCP_model_caract <- merge(LGCP_model_caract, nsim_valid_LGCP,
                            by.x = "STN", by.y = "stn")

LGCP_model_caract <- LGCP_model_caract %>% 
  mutate(residual_check = ifelse(p_value_envelope > test_value, FALSE, TRUE))

print(LGCP_model_caract$STN[LGCP_model_caract$residual_check==TRUE])

# check the variance and scale parameter to detect impossible numeric value
# when var~0 = the LGCP degenerates into a simple Poisson process
# when scale~inf = confusion large-scale structure with deterministic trends
LGCP_model_caract$field_check <- NA
for (i in 1:nrow(LGCP_model_caract)){
  if (LGCP_model_caract$scale_ratio[i] > 1){
    LGCP_model_caract$field_check[i] <- FALSE
  } else if(LGCP_model_caract$var[i] < 0.001){
    LGCP_model_caract$field_check[i] <- FALSE
  } else {
    LGCP_model_caract$field_check[i] <- TRUE
  }
}

LGCP_good_fit <- LGCP_model_caract %>% 
  filter(field_check==TRUE) %>% filter(residual_check==TRUE)

## Comparison IHP vs LGCP ####
IHP_LGCP_caract <- merge(LGCP_good_fit,ihP_model_caract, by.x = "STN", by.y = "stn")

select_step_1 <- data.frame(
  STN = unique(IHP_LGCP_caract$STN),
  lambda_score = NA,
  K_score = NA,
  cor.coef = NA,
  lm.coef = NA
)

for (i in 1:nrow(select_step_1)){
  stn <- select_step_1$STN[i]
  data <- IHP_LGCP_caract %>% filter(STN == stn)
  
  if(data$lambda_score.x < data$lambda_score.y){
    select_step_1$lambda_score[i] <- "LGCP"
  } else {
    select_step_1$lambda_score[i] <- "IHP"
  }
  
  if(data$K_score.x < data$K_score.y){
    select_step_1$K_score[i] <- "LGCP"
  } else {
    select_step_1$K_score[i] <- "IHP"
  }
  
  if (data$residual_check.y == TRUE){
    if(abs(1-data$cor.coef.x) < abs(1-data$cor.coef.y)){
      select_step_1$cor.coef[i] <- "LGCP"
    } else {
      select_step_1$cor.coef[i] <- "IHP"
    }
    
    if(abs(1-data$lm.coef.x) < abs(1-data$lm.coef.y)){
      select_step_1$lm.coef[i] <- "LGCP"
    } else {
      select_step_1$lm.coef[i] <- "IHP"
    }  
  } else {
    select_step_1$cor.coef[i] <- "LGCP"
    select_step_1$lm.coef[i] <- "LGCP"
  }

  
}

select_step_1 <- select_step_1 %>% 
  mutate(residual = ifelse(lm.coef==cor.coef, lm.coef, NA)) %>%
  select(STN,lambda_score,K_score,residual)

### Select one model per station ####
select_step_1$selected_model <- NA
for (i in 1:nrow(select_step_1)){
  IHP <- 0
  LGCP <- 0
  for (j in 2:4){
    if(!is.na(select_step_1[i,j])){
      if(select_step_1[i,j]=="IHP"){
        IHP <-IHP + 1
      }
      if(select_step_1[i,j]=="LGCP"){
        LGCP <-LGCP + 1
      }
    }
  }
  data <- data.frame(
    model = c("IHP","LGCP"),
    occurence = c(IHP,LGCP)
  )
  if (max(data$occurence)==1){
    select_step_1$selected_model[i] <- "equality"
  } else {
    select_step_1$selected_model[i] <- data$model[
      data$occurence==max(data$occurence)]
  }
}
rm(data,i,j,IHP,LGCP)

# correction if IHP chosen with bad residual
for (i in 1:nrow(select_step_1)){
  stn <- select_step_1$STN[i]
  data <- IHP_LGCP_caract %>% filter(STN==stn)
  if (data$residual_check.y == FALSE){
    select_step_1$selected_model[i] <- "LGCP"
  }
}
rm(stn,STN,i,data)


### ### ###
## LWPP ####
### ### ###
LWPP_process_list <- list()
for (name in names(process_list)){
  if (substr(name,start = 5, stop = 9) == "lwppp"){
    LWPP_process_list[[name]] <- process_list[[name]]
  }
}
rm(name)


LWPP_model_caract <- data.frame()
for (i in 1:length(LWPP_process_list)){
  LWPP_model_caract <- rbind(LWPP_model_caract,
                            data.frame(
                              stn = substr(names(LWPP_process_list[i]),start = 11,
                                           stop = 13),
                              model = "LWPP",
                              formula = deparse(
                                LWPP_process_list[[i]][["trend"]][[2]])
                            )
  )
}
rm(i)

LWPP_model_caract <- merge(LWPP_model_caract, metrics %>% filter(model == "lwppp"),
                          by.x = c("stn"), by.y = c("STN"))

# check station that not pass the envelope test
LWPP_model_caract <- LWPP_model_caract %>% 
  mutate(residual_check = ifelse(p_value_envelope > 0.025, FALSE, TRUE))

print(nrow(LWPP_model_caract %>% filter(residual_check==TRUE)))

#saveRDS(LWPP_model_caract, paste(
#  here(),"/point_process/Data/LWPP_model_caract.rds", sep=""))

## Comparison IHP vs LWPP ####
IHP_LWPP_caract <- merge(LWPP_model_caract %>% filter(residual_check==TRUE),
                         ihP_model_caract, by.x = "stn", by.y = "stn")

select_step_2 <- data.frame(
  STN = unique(IHP_LWPP_caract$stn),
  lambda_score = NA,
  K_score = NA,
  cor.coef = NA,
  lm.coef = NA
)

for (i in 1:nrow(select_step_2)){
  STN <- select_step_2$STN[i]
  data <- IHP_LWPP_caract %>% filter(stn == STN)
  
  if(data$lambda_score.x < data$lambda_score.y){
    select_step_2$lambda_score[i] <- "LWPP"
  } else {
    select_step_2$lambda_score[i] <- "IHP"
  }
  
  if(data$K_score.x < data$K_score.y){
    select_step_2$K_score[i] <- "LWPP"
  } else {
    select_step_2$K_score[i] <- "IHP"
  }
  
  if (data$residual_check.y == TRUE){
    if(abs(1-data$cor.coef.x) < abs(1-data$cor.coef.y)){
      select_step_2$cor.coef[i] <- "LWPP"
    } else {
      select_step_2$cor.coef[i] <- "IHP"
    }
    
    if(abs(1-data$lm.coef.x) < abs(1-data$lm.coef.y)){
      select_step_2$lm.coef[i] <- "LWPP"
    } else {
      select_step_2$lm.coef[i] <- "IHP"
    }  
  } else {
    select_step_2$cor.coef[i] <- "LWPP"
    select_step_2$lm.coef[i] <- "LWPP"
  }
  
  
}

select_step_2 <- select_step_2 %>% 
  mutate(residual = ifelse(lm.coef==cor.coef, lm.coef, "ex_aequo")) %>%
  select(STN,lambda_score,K_score,residual)

### Select one model per station ####
select_step_2$selected_model <- NA
for (i in 1:nrow(select_step_2)){
  IHP <- 0
  LWPP <- 0
  for (j in 2:4){
    if(!is.na(select_step_2[i,j])){
      if(select_step_2[i,j]=="IHP"){
        IHP <-IHP + 1
      }
      if(select_step_2[i,j]=="LWPP"){
        LWPP <-LWPP + 1
      }
    }
  }
  data <- data.frame(
    model = c("IHP","LWPP"),
    occurence = c(IHP,LWPP)
  )
  if (max(data$occurence)==1){
    select_step_2$selected_model[i] <- "equality"
  } else {
    select_step_2$selected_model[i] <- data$model[
      data$occurence==max(data$occurence)]
  }
}
rm(data,i,j,IHP,LWPP)

# correction if IHP chosen with bad residuals
for (i in 1:nrow(select_step_2)){
  STN <- select_step_2$STN[i]
  data <- IHP_LWPP_caract %>% filter(stn==STN)
  if (data$residual_check.y == FALSE){
    select_step_2$selected_model[i] <- "LWPP"
  }
}
rm(stn,STN,i,data)

## Comparison IHP vs LGCP vs LWPP ####

