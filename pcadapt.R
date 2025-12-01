library(pcadapt)
library(qvalue)
library(VennDiagram)
library(ggplot2)
library(patchwork)

plotcolors <- c("#ed2224", "#faa31a", "#add7e5", "#274491", "#c861a5","#8252a1")

popdata <- read.csv("D:/yzy/Urban_selection/habitat_population_data.csv", header=T)  
popbed <- popdata[,c("ID","pop")] #just population identity
poplist.names <- popbed[,2] #just population list

# read annotation info
annotation <- read.csv("D:/yzy/Urban_selection/modified_ALL_SNPs_annotated.csv")  

# read in bed file per population pair
R1bed <- read.pcadapt("D:/yzy/Urban_selection/populationVCF/modified_river1.bed", type = "bed")  
R2bed <- read.pcadapt("D:/yzy/Urban_selection/populationVCF/modified_river2.bed", type = "bed")
R3bed <- read.pcadapt("D:/yzy/Urban_selection/populationVCF/modified_river3.bed", type = "bed")

xR1 <- pcadapt(input = R1bed, K = 15)
xR2 <- pcadapt(input = R2bed, K = 15)   
xR3 <- pcadapt(input = R3bed, K = 15)   

# preliminary determination of PCs to retain in each population pair
R1scree <- plot(xR1, option = "screeplot") 
R1_1<- plot(xR1, i=1,j=2, option = "scores", pop = c(poplist.names[1:10], poplist.names[31:40])) + ggtitle("") +
  theme(legend.position="none") 
R1_2<- plot(xR1, i=3,j=4, option = "scores", pop = c(poplist.names[1:10], poplist.names[31:40]))+ ggtitle("") +
  theme(legend.position="none")
R1_3<- plot(xR1, i=5,j=6, option = "scores", pop = c(poplist.names[1:10], poplist.names[31:40])) + ggtitle("") +
  theme(legend.position="none")
R1_4<- plot(xR1, i=7,j=8, option = "scores", pop = c(poplist.names[1:10], poplist.names[31:40]))+ ggtitle("") +
  theme(legend.position="none") 

R2scree <- plot(xR2, option = "screeplot") 
R2_1 <- plot(xR2, i=1,j=2, option = "scores", pop = c(poplist.names[11:20], poplist.names[41:49])) + ggtitle("") +
  theme(legend.position="none")
R2_2 <- plot(xR2, i=3,j=4, option = "scores", pop = c(poplist.names[11:20], poplist.names[41:49])) + ggtitle("") +
  theme(legend.position="none")
R2_3 <- plot(xR2, i=5,j=6, option = "scores", pop = c(poplist.names[11:20], poplist.names[41:49]))+ ggtitle("") +
  theme(legend.position="none")
R2_4 <- plot(xR2, i=7,j=8, option = "scores", pop = c(poplist.names[11:20], poplist.names[41:49])) + ggtitle("") +
  theme(legend.position="none")

R3scree <- plot(xR3, option = "screeplot")
R3_1 <- plot(xR3, i=1,j=2, option = "scores", pop = c(poplist.names[21:30], poplist.names[50:59])) + ggtitle("") +
  theme(legend.position="none")
R3_2 <- plot(xR3, i=3,j=4, option = "scores", pop = c(poplist.names[21:30], poplist.names[50:59])) + ggtitle("") +
  theme(legend.position="none")
R3_3 <- plot(xR3, i=5,j=6, option = "scores", pop = c(poplist.names[21:30], poplist.names[50:59]))+ ggtitle("") +
  theme(legend.position="none") 
R3_4 <- plot(xR3, i=7,j=8, option = "scores", pop = c(poplist.names[21:30], poplist.names[50:59])) + ggtitle("") +
  theme(legend.position="none")

#plot with patchwork
(R1scree + ((R1_1 + R1_2)/(R1_3 + R1_4)) )
(R2scree + ((R2_1 + R2_2)/(R2_3 + R2_4)) ) 
(R3scree + ((R3_1 + R3_2)/(R3_3 + R3_4)) )

### PCAs
xR1 <- pcadapt(input = R1bed, K = 3, method="mahalanobis", LD.clumping = list(size = 100, thr = 0.1), min.maf = 0.01)
plot(xR1, option = "qqplot")
hist(xR1$pvalues, 
     breaks = 50, 
     col = "lightblue", 
     main = "P-value Frequency Distribution", 
     xlab = "P-value", 
     ylab = "Frequency")

xR2 <- pcadapt(input = R2bed, K = 5, method="mahalanobis", LD.clumping = list(size = 100, thr = 0.1), min.maf = 0.01)
plot(xR2, option = "qqplot")
hist(xR2$pvalues, 
     breaks = 50, 
     col = "lightblue", 
     main = "P-value Frequency Distribution", 
     xlab = "P-value", 
     ylab = "Frequency")


xR3 <- pcadapt(input = R3bed, K = 6, method="mahalanobis", LD.clumping = list(size = 100, thr = 0.1), min.maf = 0.01)
plot(xR3, option = "qqplot")
hist(xR3$pvalues, 
     breaks = 50, 
     col = "lightblue", 
     main = "P-value Frequency Distribution", 
     xlab = "P-value", 
     ylab = "Frequency")

# combine PCA pvalues with ensembl and position info
R1_pca_snps_annotated <- data.frame(annotation, Score.pval = xR1$pvalues) 
#pvalues are in same order as SNP rows
R2_pca_snps_annotated <- data.frame(annotation, Score.pval = xR2$pvalues)
R3_pca_snps_annotated <- data.frame(annotation, Score.pval = xR3$pvalues)

### Outlier SNPs 
# combine into single dataframe
annotated_results_temp <- data.frame(rowID=annotation$rowID, BPcum=annotation$BPcum,
                                     ID=annotation$ID,    Trans=annotation$Trans,  CHROM=annotation$CHROM, POS=annotation$POS,
                                     REF=annotation$REF, ALT=annotation$ALT,       Ensembl_Gene_ID= annotation$gene_id,
                                     Ensembl_Gene_Name=annotation$gene_name, 
                                     START=annotation$start, END=annotation$end, chrompos=annotation$chrompos)

# Merge by chromosome and position
annotated_results_a <- merge(annotated_results_temp,
                             R1_pca_snps_annotated[,c("chrompos","Score.pval")], by="chrompos",  all.x=T)
names(annotated_results_a)[length(names(annotated_results_a))] <- "R1_PCA_pvalue"

annotated_results_b <- merge(annotated_results_a,
                             R2_pca_snps_annotated[,c("chrompos","Score.pval")],by="chrompos", all.x=T)
names(annotated_results_b)[length(names(annotated_results_b))] <- "R2_PCA_pvalue"

annotated_results_c <- merge(annotated_results_b,
                             R3_pca_snps_annotated[,c("chrompos","Score.pval")], by="chrompos",all.x=T)
names(annotated_results_c)[length(names(annotated_results_c))] <- "R3_PCA_pvalue"

#annotated_results_d <- merge(annotated_results_c,
                             #assoc_habitat_annotated[,c("chrompos","Score.pval", "variant.id")],by="chrompos", all.x=T)
#names(annotated_results_d)[length(names(annotated_results_d))-1] <- "habitat_pvalue"
#names(annotated_results_d)[length(names(annotated_results_d))] <- "habitat_variant.id"
annotated_results <- annotated_results_c
head(annotated_results)

## qvalue correction for PCA outliers
alpha <- 0.001 #significance level
FDR <- 0.01  # FDR 1%

annotated_results$R1qval <- qvalue(annotated_results$R1_PCA_pvalue, fdr.level=FDR)$qvalues
annotated_results$R2qval <- qvalue(annotated_results$R2_PCA_pvalue, fdr.level=FDR)$qvalues
annotated_results$R3qval <- qvalue(annotated_results$R3_PCA_pvalue, fdr.level=FDR)$qvalues

#add column to identify outliers that have qvalues below threshold alpha
annotated_results$R1sig <- ifelse(annotated_results$R1qval<alpha, "outlier", "background")
annotated_results$R2sig <- ifelse(annotated_results$R2qval<alpha, "outlier", "background")
annotated_results$R3sig <- ifelse(annotated_results$R3qval<alpha, "outlier", "background")

### Outliers across sites/tests
library(VennDiagram)
library(ggplot2)
library(patchwork)

# Urban associated SNPs
#subset by population
R1_pca_SNPs <-  subset(annotated_results, R1sig=="outlier" & !is.na(R1sig))  #River1
R2_pca_SNPs <-  subset(annotated_results, R2sig=="outlier" & !is.na(R2sig))  #River2
R3_pca_SNPs <-  subset(annotated_results, R3sig=="outlier" & !is.na(R3sig)) #River3

#intersection of populations
R3_R1_pca_SNPs <- intersect(R1_pca_SNPs$chrompos, R3_pca_SNPs$chrompos)  
#River1 x River3
R1_R2_pca_SNPs <- intersect(R1_pca_SNPs$chrompos, R2_pca_SNPs$chrompos) 
#River1 x River2
R3_R2_pca_SNPs <- intersect(R3_pca_SNPs$chrompos, R2_pca_SNPs$chrompos)  
#River2 x River3

all_PCA_intersect_SNPs <- ((intersect(R3_R1_pca_SNPs, R2_pca_SNPs$chrompos)))  
#overlap in all 3 municipalities

SNPlist_chrompos <- list(unique(R1_pca_SNPs$chrompos), unique(R2_pca_SNPs$chrompos),
                         unique(R3_pca_SNPs$chrompos),
                         unique(annotated_results[match(R1_R2_pca_SNPs,
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(R3_R1_pca_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(R3_R2_pca_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(all_PCA_intersect_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]))   #candidate urban SNPs
names(SNPlist_chrompos) <- c("R1_SNPs", "R2_SNPs", "R3_SNPs", "R1_R2_pca_SNPs", 
                             "R3_R1_pca_SNPs", "R3_R2_pca_SNPs", "all_PCA_intersect_SNPs")

## Visualize with Venn diagram
R1_pca_SNPs <- R1_pca_SNPs$chrompos
R2_pca_SNPs <- R2_pca_SNPs$chrompos
R3_pca_SNPs <- R3_pca_SNPs$chrompos

grid.newpage()
draw.triple.venn(area1 = length(R1_pca_SNPs),
                 area2 = length(R2_pca_SNPs),
                 area3 = length(R3_pca_SNPs),
                 n12 = length(R1_R2_pca_SNPs),
                 n13 =  length(R3_R1_pca_SNPs),
                 n23 =  length(R3_R2_pca_SNPs), 
                 n123 = length(all_PCA_intersect_SNPs), 
                 category = c("R1", "R2", "R3"), 
                 lty = "blank", show.numbers = TRUE, 
                 fill = c("#C861A5", "springgreen2","#478BCA"))

pcadapt.parallel <- data.frame(
  R1_R2 = c(R1_R2_pca_SNPs, rep(NA, max(0, max(length(R3_R1_pca_SNPs), length(R3_R2_pca_SNPs)) - length(R1_R2_pca_SNPs)))),
  R3_R1 = c(R3_R1_pca_SNPs, rep(NA, max(0, max(length(R1_R2_pca_SNPs), length(R3_R2_pca_SNPs)) - length(R3_R1_pca_SNPs)))),
  R3_R2 = c(R3_R2_pca_SNPs, rep(NA, max(0, max(length(R1_R2_pca_SNPs), length(R3_R1_pca_SNPs)) - length(R3_R2_pca_SNPs)))))
#write.csv(pcadapt.parallel, file = "D:/yzy/Urban_selection/pcadapt.parallel.csv")

## Manhattan Plots
library(ggplot2)
library(patchwork)

#chromosome and position of all significant SNPs
nCHR <- length(unique(annotated_results$CHROM))
chrombreaks <- c(median(annotated_results[annotated_results$CHROM==1,"BPcum"]), 
                 median(annotated_results[annotated_results$CHROM==2,"BPcum"]), 
                 median(annotated_results[annotated_results$CHROM==3,"BPcum"]), 
                 median(annotated_results[annotated_results$CHROM==4,"BPcum"]), 
                 median(annotated_results[annotated_results$CHROM==5,"BPcum"]), 
                 median(annotated_results[annotated_results$CHROM==6,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==7,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==8,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==9,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==10,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==11,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==12,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==13,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==14,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==15,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==16,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==17,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==18,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==19,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==20,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==21,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==22,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==23,"BPcum"]),
                 median(annotated_results[annotated_results$CHROM==24,"BPcum"]),
                 median(c(max(annotated_results[annotated_results$CHROM==24,"BPcum"]),
                          max(annotated_results[,"BPcum"]))))   ## chromosome midpoints for labelling

#combo_fst <- read.csv("D:/yzy/Example_PNAS_lizards_datafiles/combined_FST.csv")

## Manhattan plots by Municipality
# River Pudong
R1_pca_manhattan <- ggplot(annotated_results, aes(x = BPcum, y = -log10(R1qval) )) + 
                    geom_point(alpha = 1, size = 2, color="#BDBBBB") +
                    geom_point(data=annotated_results[match(SNPlist_chrompos$R1_R2_pca_SNPs,annotated_results$chrompos),], 
                               aes(x=BPcum, y=-log10(R1qval)), shape=21, fill="pink", color="black", size=2, stroke = 0.3) + 
                    geom_point(data=annotated_results[match(SNPlist_chrompos$R3_R1_pca_SNPs,annotated_results$chrompos),], 
                               aes(x=BPcum, y=-log10(R1qval)), shape=21, fill="pink", color="black", size=2, stroke = 0.3) + 
                    geom_point(data=annotated_results[match(SNPlist_chrompos$all_PCA_intersect_SNPs,annotated_results$chrompos),], 
                               aes(x=BPcum, y=-log10(R1qval)), shape=21, fill="red", color="black", size=2, stroke = 0.3) + 
                    labs(x = NULL,  y = "-log10(qvalue)") +  theme_minimal() +   
                    ylim(c(-log10(0.001),100)) +
                    theme(legend.position = "none", panel.border = element_blank(), 
                          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
                          axis.text = element_text(colour = "black"), 
                          axis.title = element_text(colour = "black")) + 
                    scale_x_continuous(breaks=chrombreaks, 
                                       labels=c("1","2","3","4","5","6","7","8", 
                                                "9","10","11","12","13","14","15",
                                                "16","17","18","19","20","21","22",
                                                "23","24",""))
R1_pca_manhattan

# River Minhang
R2_pca_manhattan <- ggplot(annotated_results, aes(x = BPcum, y = -log10(R2qval) )) +  
                    geom_point(alpha = 1, size = 2, color="#BDBBBB") +  
                    geom_point(data=annotated_results[match(SNPlist_chrompos$R1_R2_pca_SNPs,annotated_results$chrompos),], 
                               aes(x=BPcum, y=-log10(R2qval)), shape=21, fill="pink", color="black", size=2, stroke = 0.3) + 
                    geom_point(data=annotated_results[match(SNPlist_chrompos$R3_R2_pca_SNPs,annotated_results$chrompos),], 
                               aes(x=BPcum, y=-log10(R2qval)), shape=21, fill="pink", color="black", size=2, stroke = 0.3) + 
                    geom_point(data=annotated_results[match(SNPlist_chrompos$all_PCA_intersect_SNPs,annotated_results$chrompos),], 
                               aes(x=BPcum, y=-log10(R2qval)), shape=21, fill="red", color="black", size=2, stroke = 0.3) + 
                    labs(x = NULL,  y = "-log10(qvalue)") +  theme_minimal() +  
                    ylim(c(-log10(0.001),100)) +
                    theme(legend.position = "none", panel.border = element_blank(), 
                          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
                          axis.text = element_text(colour = "black"), 
                          axis.title = element_text(colour = "black")) + 
                    scale_x_continuous(breaks=chrombreaks, 
                                       labels=c("1","2","3","4","5","6","7","8", 
                                                "9","10","11","12","13","14","15",
                                                "16","17","18","19","20","21","22",
                                                "23","24",""))
R2_pca_manhattan

# River Yangpu
R3_pca_manhattan <- ggplot(annotated_results, aes(x = BPcum, y = -log10(R3qval))) + 
                    geom_point(alpha = 1, size = 2, color="#BDBBBB") +  
                    geom_point(data=annotated_results[match(SNPlist_chrompos$R3_R1_pca_SNPs, annotated_results$chrompos),], 
                               aes(x=BPcum, y=-log10(R3qval)), shape=21, fill="pink", color="black", size=2, stroke = 0.3) + 
                    geom_point(data=annotated_results[match(SNPlist_chrompos$R3_R2_pca_SNPs, annotated_results$chrompos),], 
                               aes(x=BPcum, y=-log10(R3qval)), shape=21, fill="pink", color="black", size=2, stroke = 0.3) + 
                    geom_point(data=annotated_results[match(SNPlist_chrompos$all_PCA_intersect_SNPs, annotated_results$chrompos),], 
                    aes(x=BPcum, y=-log10(R3qval)), shape=21, fill="red", color="black", size=2, stroke = 0.3) + 
                    labs(x = NULL, y = "-log10(qvalue)") + theme_minimal() +
                    ylim(c(-log10(0.001),100)) +
                    theme(legend.position = "none", panel.border = element_blank(),  
                          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
                          axis.text = element_text(colour = "black"), 
                          axis.title = element_text(colour = "black")) + 
                    scale_x_continuous(breaks=chrombreaks, 
                                       labels=c("1","2","3","4","5","6","7","8", 
                                                "9","10","11","12","13","14","15",
                                                "16","17","18","19","20","21","22",
                                                "23","24",""))
R3_pca_manhattan

# plot together with patchwork
R1_pca_manhattan / R2_pca_manhattan / R3_pca_manhattan 

