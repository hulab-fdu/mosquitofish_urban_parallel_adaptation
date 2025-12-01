library(psych)
library(adespatial)
library(spdep)
library(vegan)    
library(adegenet)
library(ape)
library(daisy)
library(cluster)

dat <- read.PLINK("D:/yzy/Urban_selection_RDA/all_LDfiltered.raw", parallel=F)
dat                    # 59 individuals; 8,597 SNPs; 12.68% NA
gen <- as.matrix(dat)  # Extract the matrix of genotypes

# we will impute NAs using the most common genotype at each SNP across all populations
gen[1:10, ] <- apply(gen[1:10, ], 2, function(x) { col_mode <- as.numeric(names(which.max(table(na.omit(x))))) 
                                                   ifelse(is.na(x), col_mode, x) })
gen[11:20, ] <- apply(gen[11:20, ], 2, function(x) { col_mode <- as.numeric(names(which.max(table(na.omit(x))))) 
                                                     ifelse(is.na(x), col_mode, x) })
gen[21:30, ] <- apply(gen[21:30, ], 2, function(x) { col_mode <- as.numeric(names(which.max(table(na.omit(x))))) 
                                                     ifelse(is.na(x), col_mode, x) })
gen[31:40, ] <- apply(gen[31:40, ], 2, function(x) { col_mode <- as.numeric(names(which.max(table(na.omit(x))))) 
                                                     ifelse(is.na(x), col_mode, x) })
gen[41:49, ] <- apply(gen[41:49, ], 2, function(x) { col_mode <- as.numeric(names(which.max(table(na.omit(x))))) 
                                                     ifelse(is.na(x), col_mode, x) })
gen[50:59, ] <- apply(gen[50:59, ], 2, function(x) { col_mode <- as.numeric(names(which.max(table(na.omit(x))))) 
                                                     ifelse(is.na(x), col_mode, x) })
sum(is.na(gen)) # No NA

design = read.csv("environment_data.csv",header=T)
rownames(design) <- as.character(design[, 1])
design <- design[, -1]
design$habitat <- as.factor(design$habitat)
design$river <- as.factor(design$river)
design$sex <- as.factor(design$sex)

## Using Pcoa：habitat/river/sex
genet.pcoa=pcoa(daisy(gen[,1:ncol(gen)], metric="euclidean"))
genet.pcoa$values
ordistep(rda(genet.pcoa$vectors[, 1:22] ~ design$habitat + design$river + design$sex, scale=F))
gene.rda=rda(formula = genet.pcoa$vectors[, 1:22] ~ design$habitat + design$river + design$sex, scale = F)
#test significance of global model
anova(gene.rda, step=1000) #0.001 ***
#Test significance for each variable
anova(gene.rda, step=1000, by='margin')
#design$habitat  1    14.10 1.6874  0.001 ***
#design$river    2    44.60 2.6682  0.001 ***
#design$sex      1     8.16 0.9764  0.551         
RsquareAdj(gene.rda) #0.06560985

## Global RDA with only significant factors according to ordistep
gene.rda.1=rda(formula = genet.pcoa$vectors[, 1:22] ~ design$river + design$habitat, scale = F)
#test significance of global model
anova(gene.rda.1, step=1000) #0.001 ***
#Test significance for each variable
anova(gene.rda.1, step=1000, by='margin')
#design$river    2    45.24 2.7076  0.001 ***
#design$habitat  1    14.13 1.6915  0.001 ***
RsquareAdj(gene.rda.1) #0.06601066
summary(gene.rda.1)

#Partial db-RDA for river and control for habitat
gene.rda.2=rda(genet.pcoa$vectors[,1:22],as.numeric(design$river), as.numeric(design$habitat), scale=F)
#Test significance of the model
anova(gene.rda.2, step=1000) #1.1679  0.139
#Compute Rsquare     
RsquareAdj(gene.rda.2) #0.002906953

#Partial db-RDA for habitat and control for river
gene.rda.3=rda(genet.pcoa$vectors[,1:22], as.numeric(design$habitat), as.numeric(design$river), scale=F)
#Test significance of the model
anova(gene.rda.3, step=1000) #1.5935  0.001 ***
#Compute Rsquare     
RsquareAdj(gene.rda.3) #0.0102771


## Plot RDA
library(ggplot2)
library(ggrepel)
sommaire = summary(gene.rda.1)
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
df2subset<-df2[c("Axis.1", "Axis.2"),]
title_lab=expression(bold(paste(" adj. ",R^{2}," = 0.066;"," P-value"," < 0.001"))) # fill with you own stats in sommaire

# Make the plot
gene.rda.plot2 <- ggplot() + 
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
  geom_segment(data=df2subset, aes(x=0, xend=RDA1, y=0, yend=RDA2), 
               color="red", arrow=arrow(length=unit(0.01, "npc"))) + 
  labs(x="RDA1 (6.8%)", y="RDA2 (2.8%)") + 
  #ggtitle(title_lab) + 
  geom_text_repel(data=df2subset, aes(x=RDA1, y=RDA2, label=c("River", "Habitat Type**")), size=3.2, direction="y") +
  scale_x_continuous(limits = c(-100,100))+ 
  scale_x_continuous(limits = c(-5,5))+
  scale_y_continuous(limits = c(-5,5))+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "none" ) 
gene.rda.plot2

