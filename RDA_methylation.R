library(psych)    
library(vegan)
library(adegenet)
library(dplyr)
library(fmsb)
library(gsl)
library(ape)
library(cluster)
library(data.table)
library(readr)
library(ggplot2)
library(ggrepel)

setwd("D:/yzy/WGBS.cov")

# Import the methylation data
genet = fread("persent_methylation.csv")
genet_df <- as.data.frame(genet)
sample = read.csv("samples.csv")
genet = cbind(sample, genet_df)
genet$sample <- as.character(genet$sample)
rownames(genet) <- genet$sample
genet$sample <- NULL
genet <- genet[, -1]
str(genet)

# Import the environment data
design = read.csv("environment_data.csv",header=T)
rownames(design) <- as.character(design[, 1])
design <- design[, -1]
design$habitat <- as.factor(design$habitat)
design$river <- as.factor(design$river)
design$sex <- as.factor(design$sex)

# produire PCOA 
methyl.pcoa=pcoa(daisy(genet[,1:ncol(genet)], metric="euclidean"))
methyl.pcoa$values # get cumul_eig value cumulative to 50% percent
# forword delection 
ordistep(rda(methyl.pcoa$vectors[, 1:25] ~ design$habitat + design$river + design$sex, scale=F))

#Global RDA 
methyl.rda=rda(formula = methyl.pcoa$vectors[, 1:25] ~ design$habitat + design$river + design$sex, scale = F)
#test significance of global model
anova(methyl.rda, step=1000)#0.001 ***
#Test significance for each variable
anova(methyl.rda, step=1000, by='margin')
#design$habitat  1  2073006 1.4676  0.013 *   
#design$river    2  8065584 2.8551  0.001 ***
#design$sex      1  1248368 0.8838  0.739     
#Compute Rsquare     
RsquareAdj(methyl.rda) #0.06615878

#Global RDA with only significant factors according to ordistep
methyl.rda.1=rda(formula = methyl.pcoa$vectors[, 1:25] ~ design$habitat + design$river, scale = F)
#test significance of global model
anova(methyl.rda.1, step=1000)#0.001 ***
#Test significance for each variable
anova(methyl.rda.1, step=1000, by='margin')
#design$habitat  1  2027757 1.4386  0.018 * 
#design$river    2  8173685 2.8995  0.001 ***
#Compute Rsquare     
RsquareAdj(methyl.rda.1) #0.06813176
summary(methyl.rda.1)

#Partial db-RDA for river and control for habitat
methyl.rda.2=rda(methyl.pcoa$vectors[,1:25],as.numeric(design$river), as.numeric(design$habitat), scale=F)
#Test significance of the model
anova(methyl.rda.2, step=1000) #2.576  0.001 ***
#Compute Rsquare     
RsquareAdj(methyl.rda.2) #0.02674304

#Partial db-RDA for habitat and control for river
methyl.rda.3=rda(methyl.pcoa$vectors[,1:25], as.numeric(design$habitat), as.numeric(design$river), scale=F)
#Test significance of the model
anova(methyl.rda.3, step=1000) #1.3889  0.013 *
#Compute Rsquare     
RsquareAdj(methyl.rda.3) #0.006599806

# Plotting RDA
library(ggplot2)
sommaire = summary(methyl.rda.1)
sommaire
df1  <- data.frame(sommaire$sites[,1:2])       # PC1 and PC2
df2  <- data.frame(sommaire$species[,1:2])

# prepare df1 with group info
df1<-merge(df1, design, by=0, all=TRUE)
rownames(df1)=df1$Row.names
df1$Row.names <- NULL
colnames(df1)
df1$habitat<-as.factor(df1$habitat)
df1$river<-as.factor(df1$river)
df1$sex<-as.factor(df1$sex)
df1=df1[ order(df1$river), ]

# prepare df2 
df2subset<-df2[c("Axis.1","Axis.2"),]
title_lab=expression(bold(paste(" adj. ",R^{2}," = 0.068;"," P-value"," < 0.001"))) # fill with you own stats in sommaire

# Make the plot
methyl.rda.plot2 <- ggplot() + 
  geom_point(size=3, data=df1, aes(x=RDA1, y=RDA2, fill=habitat, color=habitat, shape=river)) + 
  scale_shape_manual(values=c(21, 22, 23)) +  
  scale_fill_manual(values=c('green', "red")) + 
  scale_color_manual(values=c('green', "red")) +
  guides(fill=guide_legend(override.aes=list(shape=21, size=3, fill=c('green', "red"), order = 2)),
         shape=guide_legend(override.aes=list(shape=c(21,22,23), size=c(3, 3, 3)), order = 1),
         size=FALSE) + 
  geom_hline(yintercept=0, linetype="dotted") +
  geom_vline(xintercept=0, linetype="dotted") +
  coord_fixed() + 
  theme(legend.spacing.x = unit(0.5, 'cm'), legend.spacing.y = unit(0, 'cm')) +  
  geom_segment(data=df2subset, aes(x=0, xend=RDA1, y=0, yend=RDA2), 
               color="red", arrow=arrow(length=unit(0.01, "npc"))) + 
  labs(x="RDA1 (5.8%)", y="RDA2 (3.5%)") + 
  #ggtitle(title_lab) + 
  geom_text_repel(data=df2subset, aes(x=RDA1, y=RDA2, label=c("River***", "Habitat Type*")), size=3.3, direction="y") +
  scale_x_continuous(limits = c(-100,100)) + scale_y_continuous(limits = c(-100,100))+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "none" ) 
methyl.rda.plot2
