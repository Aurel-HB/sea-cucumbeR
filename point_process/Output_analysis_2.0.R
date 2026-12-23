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

process_list <- readRDS(paste(
  here(),"/point_process/Output/process_list.rds",sep=""))

Result_goodness_fit <- readRDS(paste(
  here(),"/point_process/Output/Result_goodness_fit.rds",sep=""))

### ### ### ### ### ###
# Prepare data ####
### ### ### ### ### ###
all_results <- Result_goodness_fit %>%
  group_by(model) %>%
  mutate(p_adj = p.adjust(p_combined, method = "holm")) %>%   # across stations
  ungroup() %>%
  mutate(verdict = case_when(
    is.na(p_combined)     ~ "not tested",
    failure_rate > 0.2    ~ "unreliable (many failed sims)",
    p_combined < 0.05     ~ "rejected",
    TRUE                  ~ "not rejected"))

scoring_tot$model[grep("ihP", scoring_tot$model)] <- "IHP"
scoring_tot$model[grep("lwppp", scoring_tot$model)] <- "LWPP"
names(all_results)[1] <- "STN"

all_results <- merge(all_results,scoring_tot,by=c("STN","model"))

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


IHP_model_caract <- data.frame()
for (i in 1:length(ihP_process_list)){
  IHP_model_caract <- rbind(IHP_model_caract,
                            data.frame(
                              stn = substr(names(ihP_process_list[i]),start = 9,
                                           stop = 11),
                              model = "IHP",
                              formula = deparse(
                                ihP_process_list[[i]][["trend"]][[2]])
                            )
  )
}
rm(i)

IHP_model_caract <- merge(IHP_model_caract, all_results %>% filter(model == "IHP"),
                          by.x = c("stn","model"), by.y = c("STN","model"))

# check station that not pass the goodness of fit test

print(nrow(IHP_model_caract %>% filter(verdict=="not rejected")))
print(IHP_model_caract %>% filter(formula=="1"))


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

for (i in 1:nrow(LGCP_model_caract)){
  LGCP_model_caract$pattern[i] <- substr(LGCP_model_caract$pattern[i],10,12)
}
rm(i)
names(LGCP_model_caract)[1] <- "stn"

LGCP_model_caract <- merge(LGCP_model_caract, all_results %>% filter(model == "LGCP"),
                           by.x = c("stn"), by.y = c("STN"))

# check station that not pass the goodness of fit test

print(LGCP_model_caract$stn[LGCP_model_caract$verdict=="not rejected"])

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
  filter(field_check==TRUE) %>% filter(verdict=="not rejected")

## Comparison IHP vs LGCP ####
IHP_LGCP_caract <- merge(LGCP_good_fit,IHP_model_caract, by="stn")

select_step_1 <- data.frame(
  STN = unique(IHP_LGCP_caract$stn),
  lambda_score = NA,
  K_score = NA,
  LGCP_verdict = NA,
  IHP_verdict = NA
)

for (i in 1:nrow(select_step_1)){
  STN <- select_step_1$STN[i]
  data <- IHP_LGCP_caract %>% filter(stn == STN)
  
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
  select_step_1$LGCP_verdict[i] = data$verdict.x
  select_step_1$IHP_verdict[i] = data$verdict.y
}
rm(STN, data,i)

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
select_step_1 <- select_step_1 %>%
  mutate(selected_model=ifelse(IHP_verdict!="not rejected","LGCP",selected_model))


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

LWPP_model_caract <- merge(LWPP_model_caract, all_results %>%
                              filter(model == "LWPP"),
                          by.x = c("stn","model"), by.y = c("STN","model"))

# check station that not pass the envelope test

print(nrow(LWPP_model_caract %>% filter(verdict=="not rejected")))

#saveRDS(LWPP_model_caract, paste(
#  here(),"/point_process/Data/LWPP_model_caract.rds", sep=""))

## Comparison IHP vs LWPP ####
IHP_LWPP_caract <- merge(LWPP_model_caract %>% filter(verdict=="not rejected"),
                         IHP_model_caract, by.x = "stn", by.y = "stn")

select_step_2 <- data.frame(
  STN = unique(IHP_LWPP_caract$stn),
  lambda_score = NA,
  K_score = NA,
  LWPP_verdict = NA,
  IHP_verdict = NA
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
  select_step_2$LWPP_verdict[i] = data$verdict.x
  select_step_2$IHP_verdict[i] = data$verdict.y
  
}
rm(STN, data,i)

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
select_step_2 <- select_step_2 %>%
  mutate(selected_model=ifelse(IHP_verdict!="not rejected","LWPP",selected_model))

## Comparison IHP vs LGCP vs LWPP ####
comparison_3 <- all_results %>% filter(
  STN %in% intersect(select_step_1$stn,select_step_2$STN)) %>%
  filter(verdict=="not rejected")

select_step_3 <- data.frame(
  STN = unique(comparison_3$STN),
  lambda_score = NA,
  K_score = NA
)

for (i in 1:nrow(select_step_3)){
  stn <- select_step_3$STN[i]
  data <- comparison_3 %>% filter(STN == stn)
  
  L_min <- min(data$lambda_score)
  K_min <- min(data$K_score)
  
  select_step_3$lambda_score[i] <- data$model[data$lambda_score==L_min]
  select_step_3$K_score[i] <- data$model[data$K_score==K_min]
  
}
rm(i, K_min, L_min, data, stn)

### Select one model per station ####
select_step_3$selected_model <- NA
for (i in 1:nrow(select_step_3)){
  IHP <- 0
  LGCP <- 0
  LWPP <- 0
  for (j in 2:4){
    if(!is.na(select_step_3[i,j])){
      if(select_step_3[i,j]=="IHP"){
        IHP <-IHP + 1
      }
      if(select_step_3[i,j]=="LGCP"){
        LGCP <-LGCP + 1
      }
      if(select_step_3[i,j]=="LWPP"){
        LWPP <-LWPP + 1
      }
    }
  }
  data <- data.frame(
    model = c("IHP","LGCP","LWPP"),
    occurence = c(IHP,LGCP,LWPP)
  )
  if (max(data$occurence)==1){
    select_step_3$selected_model[i] <- "equality"
  } else {
    select_step_3$selected_model[i] <- data$model[
      data$occurence==max(data$occurence)]
  }
}
rm(data,i,j,IHP,LWPP, LGCP)

### ### ### ###
#Result  ####
### ### ### ###

## Select a result for each station ####
select_final <- data.frame(
  STN = names(list_PPP),
  selected_model = NA
)

for (i in 1:nrow(select_final)){
  stn <-select_final$STN[i]
  if(stn %in% select_step_3$STN){
    select_final$selected_model[i] <- select_step_3$selected_model[
      select_step_3$STN==stn
    ]
  } else if(stn %in% select_step_2$STN){
    select_final$selected_model[i] <- select_step_2$selected_model[
      select_step_2$STN==stn
    ]
  } else if(stn %in% select_step_1$STN){
    select_final$selected_model[i] <- select_step_1$selected_model[
      select_step_1$STN==stn
    ]
  } else {
    verdict <- IHP_model_caract$verdict[IHP_model_caract$stn==stn]
    if (verdict == "not rejected"){
      select_final$selected_model[i] <- "IHP"
    } else {
      select_final$selected_model[i] <- "No model"
    }
  }
  
}

## Map the result ####
# load an prepare data
data_2025 <- readRDS(
  paste(here(),"/process_spatiotemp_data/Data/processed/data_abun_tot.rds",
        sep = "")
)
data_2025 <- data_2025 %>% filter(year==2025) %>% select(station,X,Y,geometry)
data_map <- merge(data_2025,select_final,by.x="station",by.y="STN")


calcul_area <- readRDS(paste(here(),
                             "/workshop_spatiotemp/Data/study_calcul_area.rds",
                             sep=""))

pal <- c("equality" = "#332288", 
         "IHP" = "#D55E00", 
         "LGCP" = "#117733", 
         "LWPP" = "#882255", 
         "No model" = "#111111")

ggplot(data_map)+
  geom_sf(aes(color=selected_model, shape=selected_model), size = 5)+
  #scale_color_brewer("selected_model", type = "qua", palette = "Dark2")+
  scale_color_manual(values = pal) +
  scale_shape_manual(values = c(15,17,18,19,20))+
  geom_sf(data=calcul_area, fill = "#11111111")+
  theme(aspect.ratio = 2,
        legend.title = element_blank(),
        title = element_text(color = "black",face = "bold"),
        plot.title = element_text( size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 8,hjust = 0.5),
        panel.border = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, linetype = 'solid',
                                        colour = "white"),
        panel.background = element_rect(fill = "lightblue"),
        panel.grid.minor = element_line(linewidth = 0.25, linetype = 'solid',
                                        colour = "white"))+
  labs(title = "Model chosen by station")

## Show result per model ####
### IHP ####
IHP_model_caract$polynom <- NA
for (i in 1:nrow(IHP_model_caract)){
  formula <- IHP_model_caract$formula[i]
  Y <- grepl("y", formula)
  X <- grepl("x", formula)
  if(Y && X){
    IHP_model_caract$polynom[i] <- "polynom(x,y)"
  } else if(Y) {
    IHP_model_caract$polynom[i] <- "polynom(y)"
  } else if(X) {
    IHP_model_caract$polynom[i] <- "polynom(x)"
  }else{
    IHP_model_caract$polynom[i] <- "homogeneous"
  }
}
rm(i,formula,Y,X)

ggplot(IHP_model_caract, 
       aes(reorder(polynom, polynom, function(x) -length(x))))+
  geom_bar(fill = "#225599")+
  ylab("Number of station")+
  xlab("Intensity formulation")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank()
  )#540 222

pal2 <- c("not rejected"                  = "#225599",
          "rejected"                      = "#3377aa",
          "unreliable (many failed sims)" = "#bbccee")
ggplot(IHP_model_caract, 
       aes(reorder(verdict, verdict, function(x) -length(x)), fill=verdict))+
  geom_bar()+
  scale_fill_manual(values = pal2) +
  ylab("Number of station")+
  xlab("Goodness of fit verdict")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )#700 222

ggplot(IHP_model_caract, aes(x = polynom, fill = verdict)) + 
  geom_bar(position = "fill")

### LGCP ####
ggplot(LGCP_model_caract,
       aes(reorder(verdict, verdict, function(x) -length(x)), fill=verdict))+
  geom_bar()+
  scale_fill_manual(values = pal2) +
  ylab("Number of station")+
  xlab("Goodness of fit verdict")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

ggplot(LGCP_good_fit, aes(x = scale)) +
  geom_histogram(binwidth = 3, boundary = 0, color = "gray",fill = "#225599") +
  scale_x_continuous(
    breaks = seq(0, max(LGCP_good_fit$scale, na.rm = TRUE) + 3, by = 3))+
  ylab("Number of station")+
  xlab("Scale of the Matern (in meter)")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank()
  )

### LWPP ####
ggplot(LWPP_model_caract,
       aes(reorder(verdict, verdict, function(x) -length(x)), fill=verdict))+
  geom_bar()+
  scale_fill_manual(values = pal2) +
  ylab("Number of station")+
  xlab("Goodness of fit verdict")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

## Show global result ####
ggplot(select_final,
       aes(reorder(selected_model, selected_model, function(x) -length(x)),
           fill=selected_model))+
  geom_bar()+
  scale_fill_manual(values = pal) +
  ylab("Number of station")+
  xlab("Selected model")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

select_final$small_patch <- "No proof"
for (i in 1:nrow(select_final)){
  if (select_final$selected_model[i]=="LWPP"){
    select_final$small_patch[i] <- "True"
  }
  if (select_final$selected_model[i]=="LGCP"){
    scale <- LGCP_model_caract$scale[grep(select_final$STN[i],
                                          LGCP_model_caract$stn)]
    if (scale < 1.5){
      select_final$small_patch[i] <- "True"
    }
  }
}

ggplot(select_final,
       aes(small_patch,
           fill=small_patch))+
  geom_bar(fill=c("#bbccee","#225599"))+
  ylab("Number of station")+
  xlab("Presence of local interactions")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )
