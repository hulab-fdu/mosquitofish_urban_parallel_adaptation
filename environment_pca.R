#packages needed
library(ggplot2)
library(vegan)
library(factoextra)
library(corrplot)
library(patchwork)
library(lme4)

#read in GIS data
GISdata <- read.csv("D:/yzy/environment_analysis/data/data_pca.csv")

#Principal Components Analysis - HABITAT
urbanPCA <- prcomp(GISdata[,2:22], scale=T) 
summary(urbanPCA)   #variance by PC
eigenvals(urbanPCA)  #eigenvalues

#get the loadings for each PC
urbanPCA$rotation[,1:4]

#visualize PCA
biplot(urbanPCA)
fviz_eig(urbanPCA, addlabels = TRUE, ylim = c(0, 50))   #3 PCs

#plot loadings
M <- urbanPCA$rotation[,1:3]
rownames(M) <- c("light_night", "canopy", "Annual Mean Temperature1", "Annual Mean Diurnal Range2", "Isothermality3","Temperature Seasonality4", 
                 "Max Temp. Warmest Month5",  "Min Temp. Coldest Month6", "Annual Temperature Range7", "Mean Temp. Wettest Quarter8", 
                 "Mean Temp. Driest Quarter9", "Mean Temp. Warmest Quarter10", "Mean Temp. Coldest Quarter11", "Annual Precipitation12",
                 "Precipitation Wettest Month13",  "Precipitation Driest Month14", "Precipitation Seasonality15",  "Precipitation Wettest Quarter16", 
                 "Precipitation Driest Quarter17",  "Precipitation Warmest Quarter18", "Precipitation Coldest Quarter19")
melted_cormat <- reshape::melt(M)
level.order <- rev(rownames(M))
corplotv2 <- ggplot(melted_cormat, aes(x=X2, y=factor(X1, level = level.order),fill=value)) +
                    geom_tile(color = "white")+
                    scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0, 
                                         limit = c(min(melted_cormat$value), max(melted_cormat$value)), space = "Lab", name="Value") + 
                    theme_minimal()+ xlab(label="") + ylab(label="") +
                    theme(axis.text.x = element_text(angle = 45, vjust = 1, size = 12, hjust = 1),
                          axis.title.x = element_blank(), axis.title.y = element_blank(),
                          panel.grid.major = element_blank(),panel.border = element_blank(),
                          panel.background = element_blank(), axis.ticks = element_blank())+
                    coord_fixed(ratio=.25) + geom_text(aes(X2, X1, label = round(value,2)), color = "black", size = 3) +
                    guides(fill = guide_colorbar(barwidth = 1, barheight = 5, title.hjust = 0.5)) 
corplotv2

#Visualize contribution of variables to each principal component
g1 <-fviz_contrib(urbanPCA, choice = "var", axes = 1, top = 10, title="PC1") 
#The red dashed line on the graph above indicates the expected average contribution.
g2 <-fviz_contrib(urbanPCA, choice = "var", axes = 2, top = 10, title="PC2")
g3 <- fviz_contrib(urbanPCA, choice = "var", axes = 3, top = 10, title="PC3")
(g1 / g2  / g3)

#visualize PCA by site
PCA.df <- data.frame(GISdata, urbanPCA$x)  #combine pc scores with full dataset
PCA.df$muni <- c(rep("S1", 2), rep("S2", 2), rep("S3",2)) #add in municipality
PCA.df$habitat <- c("U", "R", "U", "R", "U", "R")  #add in habitat
#write.csv(PCA.df, "D:/yzy/environment_analysis/habitat_PCA.csv", row.names=FALSE) 
#save to archive

#test each PC and account for regional variation
#PC1
habPC1test <- lmer(PC1 ~ habitat + (1|muni), PCA.df, REML=F)
habPC1testnull <- lmer(PC1 ~   (1|muni), PCA.df, REML=F)
anova(habPC1test, habPC1testnull, test="Chisq") #significance using LRT  

# PC2
habPC2test <- lmer(PC2 ~ habitat + (1|muni), PCA.df, REML=F)
habPC2testnull <- lmer(PC2 ~   (1|muni), PCA.df, REML=F)
anova(habPC2test, habPC2testnull, test="Chisq")

#PC3
habPC3test <- lmer(PC3 ~ habitat + (1|muni), PCA.df, REML=F)
habPC3testnull <- lmer(PC3 ~   (1|muni), PCA.df, REML=F)
anova(habPC3test, habPC3testnull, test="Chisq")

#Visualize habitat variation
ggplot(PCA.df, aes(x=PC1,y=PC2, color=habitat))+ theme_bw() +  
       scale_color_manual(values=c("forest green", "black")) +    
       geom_line(aes(group=muni), lty=11, color="dark gray") +
       geom_point(cex=4) +ylim(c(-5,  5))+
       annotate("text", x=c(-4.5, 3.5), y=c(0, 0), label=c("S1", "S3")) +
       theme(legend.position="none") +  geom_text(aes(label=site), vjust=-1, size=3)+ 
       annotate("text", x=-2.5, y=-4.25, label="colder and drier") + 
       annotate("text", x=3, y=-4.25, label="less pressure in water") +
       annotate("text", x=-2.5, y=3.75, label="more dissolved oxygen and solids in water") +  
       annotate("text", x=-2.5, y=4.25, label="more night light") +
       annotate("text", x=-2.5, y=4.75, label="more canopy")



