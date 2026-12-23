#This code look at the local correlation summary for the PPP where LWPP fit well

### ### ### ### ###
#Load packages ####
### ### ### ### ###
library(colorspace)
library(fields)
library(RColorBrewer)

### ### ### ###
#Load data ####
### ### ### ###
list_PPP <- readRDS(paste(
  here(),"/via3_data_exploration/Data/processed/list_PPP_tuyau_2025.rds",
  sep=""))

LWPP_model_caract <- readRDS(paste(
  here(),"/point_process/Data/LWPP_model_caract.rds",sep=""))

### ### ### ### ###
#Prepare data  ####
### ### ### ### ###
list_PPP_LWPP <- list()
for (i in 1:nrow(LWPP_model_caract)){
  if (LWPP_model_caract$verdict[i]=="not rejected"){
    stn <- LWPP_model_caract$stn[i]
    list_PPP_LWPP[[stn]] <- list_PPP[[stn]]
  }
}

### ### ### ### ###
#Show result  ####
### ### ### ### ###
ggplot_local <- list()
#for (name in names(list_PPP_LWPP)){
#  PPP <- list_PPP_LWPP[[name]]
for (name in names(list_PPP)){
    PPP <- list_PPP[[name]]
  # Extract the local summary as for the LWPP model
  ## 2) calculate the local version of the K-function
  localKfunction <- localK(PPP, verbose = TRUE)
  ## 3) find an estimate of the interaction term
  theo <- localKfunction$theo
  nX <- npoints(PPP)
  r <- localKfunction$r
  dr <- c(diff(r), diff(r)[nX - 1])
  l1 <- vector(l = nX)
  for(i in 1:nX){
    progressreport(i,nX)
    term  <- sign(localKfunction[[i]] - theo) * 
      (localKfunction[[i]] - theo)^2 / theo * dr
    l1[i] <- exp(pmin(sum(term, na.rm = TRUE),700)) # avoid inf value
  }
  pp1 <- PPP
  pp1$marks <- l1
  
  # Show result on a plot
  z <- pp1$marks
  max_dev <- max(abs(z - 1))
  zlim <- c(1 - max_dev, 1 + max_dev)
  
  n <- 50  
  
  col_neg <- colorRampPalette(c("red4", "gray90"))(n/2)
  col_pos <- colorRampPalette(c("gray90", "blue4"))(n/2)
  col_palette <- c(col_neg, col_pos)
  
  breaks <- seq(zlim[1], zlim[2], length.out = n + 1)
  
  z_col1 <- col_palette[cut(z, breaks = breaks, include.lowest = TRUE)]
  
  ggplot_local[[name]] <- ggplot(data = data.frame(V1 = as.numeric(pp1$x),
                                                   V2 = as.numeric(pp1$y),
                                                   col = z_col1,
                                                   name = rep("PPP",PPP$n)))+
                            geom_point(aes(x=V1,y=V2),color=z_col1)+
                            ylab("")+xlab("")+
                            theme_minimal()+
                            theme(#axis.ticks = element_blank(),
                              #axis.text = element_blank()
                            )
  
}
rm(pp1,z,max_dev,zlim,n,col_neg,col_pos,col_palette,breaks,z_col1,name,PPP,
   theo,nX,r,dr,l1,i,stn,term)

#for (i in 1:length(ggplot_local)){
#  plot(ggplot_local[[i]])
#}
# show 135 and 174
#plot(ggplot_local[["135"]])
# 239 x 614