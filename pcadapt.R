library(pcadapt)
library(qvalue)
library(VennDiagram)
library(ggplot2)
library(patchwork)

plotcolors <- c("#ed2224", "#faa31a", "#add7e5", "#274491", "#c861a5","#8252a1")

popdata <- read.csv("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/habitat_population_data.csv", header=T)  
popbed <- popdata[,c("ID","pop")] #just population identity
poplist.names <- popbed[,2] #just population list

# read annotation info
#annotation <- read.csv("/Users/yangziyu/Desktop/Urban Parallel Adaptation/modified_ALL_LDfiltered_SNPs_annotated.csv")  

# read in GEA result
library(data.table)
assoc_habitat <- fread("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/assoc_habitat_merged.csv")
assoc_habitat$chrompos <- paste(assoc_habitat$chr, assoc_habitat$pos, sep="_")

# read in bed file per population pair
R1bed <- read.pcadapt("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/merge_modified_r1.bed", type = "bed")  
R2bed <- read.pcadapt("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/merge_modified_r2.bed", type = "bed")
R3bed <- read.pcadapt("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/merge_modified_r3.bed", type = "bed")

xR1 <- pcadapt(input = R1bed, K = 15)
xR2 <- pcadapt(input = R2bed, K = 15)   
xR3 <- pcadapt(input = R3bed, K = 15)   

# preliminary determination of PCs to retain in each population pair
R1scree <- plot(xR1, option = "screeplot")
R1scree
R1_1<- plot(xR1, i=1,j=2, option = "scores", pop = c(poplist.names[1:10], poplist.names[31:40])) + ggtitle("") +
  theme(legend.position="none") 
R1_2<- plot(xR1, i=3,j=4, option = "scores", pop = c(poplist.names[1:10], poplist.names[31:40]))+ ggtitle("") +
  theme(legend.position="none")
R1_3<- plot(xR1, i=5,j=6, option = "scores", pop = c(poplist.names[1:10], poplist.names[31:40])) + ggtitle("") +
  theme(legend.position="none")
R1_4<- plot(xR1, i=7,j=8, option = "scores", pop = c(poplist.names[1:10], poplist.names[31:40]))+ ggtitle("") +
  theme(legend.position="none") 

R2scree <- plot(xR2, option = "screeplot")
R2scree
R2_1 <- plot(xR2, i=1,j=2, option = "scores", pop = c(poplist.names[11:20], poplist.names[41:49])) + ggtitle("") +
  theme(legend.position="none")
R2_2 <- plot(xR2, i=3,j=4, option = "scores", pop = c(poplist.names[11:20], poplist.names[41:49])) + ggtitle("") +
  theme(legend.position="none")
R2_3 <- plot(xR2, i=5,j=6, option = "scores", pop = c(poplist.names[11:20], poplist.names[41:49]))+ ggtitle("") +
  theme(legend.position="none")
R2_4 <- plot(xR2, i=7,j=8, option = "scores", pop = c(poplist.names[11:20], poplist.names[41:49])) + ggtitle("") +
  theme(legend.position="none")

R3scree <- plot(xR3, option = "screeplot")
R3scree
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
xR1 <- pcadapt(input = R1bed, K = 3, method="mahalanobis", min.maf = 0.05, ploidy=2)
plot(xR1, option = "qqplot")
R1_hist=hist(xR1$pvalues, 
     breaks = 50, 
     col = "lightblue", 
     xlab = "P-value", 
     ylab = "Frequency")

xR2 <- pcadapt(input = R2bed, K = 2, method="mahalanobis", min.maf = 0.05, ploidy=2)
plot(xR2, option = "qqplot")
R2_hist=hist(xR2$pvalues, 
     breaks = 50, 
     col = "lightblue", 
     xlab = "P-value", 
     ylab = "Frequency")


xR3 <- pcadapt(input = R3bed, K = 5, method="mahalanobis", min.maf = 0.05, ploidy=2)
plot(xR3, option = "qqplot")
R3_hist=hist(xR3$pvalues, 
     breaks = 50, 
     col = "lightblue", 
     xlab = "P-value", 
     ylab = "Frequency")

par(mfrow = c(3, 1))
R1_hist=hist(xR1$pvalues, 
             breaks = 50, 
             col = "lightblue", 
             xlab = "P-value", 
             ylab = "Frequency")
R2_hist=hist(xR2$pvalues, 
             breaks = 50, 
             col = "lightblue", 
             xlab = "P-value", 
             ylab = "Frequency")
R3_hist=hist(xR3$pvalues, 
             breaks = 50, 
             col = "lightblue", 
             xlab = "P-value", 
             ylab = "Frequency")

### River 1 
#read in bim 
R1_bim <- read.table("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/merge_modified_r1.bim", header=FALSE)
colnames(R1_bim) <- c("CHROM","ID","CM","POS","ALT","REF")

# add row "chrompos"
R1_bim$chrompos <- paste(R1_bim$CHROM, R1_bim$POS, sep="_")
# add "BPcum"
R1_bim$POS <- as.integer(R1_bim$POS)
s <- 0
R1_bim$BPcum <- NA
for(i in unique(R1_bim$CHROM)){
  R1_bim[R1_bim$CHROM==i, "BPcum"] <- R1_bim[R1_bim$CHROM==i, "POS"] + s
  s <- s + max(R1_bim[R1_bim$CHROM==i, "POS"])}

# combine with pvalue
R1_pca_snps_annotated <- data.frame(R1_bim, Score.pval=xR1$pvalues)
R1_pca_snps_annotated$chrompos <- paste(R1_pca_snps_annotated$CHROM, 
                                        R1_pca_snps_annotated$POS, sep="_")

### River 2
# read in bim 
R2_bim <- read.table("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/merge_modified_r2.bim", header=FALSE)
colnames(R2_bim) <- c("CHROM","ID","CM","POS","ALT","REF")

# add row "chrompos"
R2_bim$chrompos <- paste(R2_bim$CHROM, R2_bim$POS, sep="_")
# add "BPcum"
R2_bim$POS <- as.integer(R2_bim$POS)
s <- 0
R2_bim$BPcum <- NA
for(i in unique(R2_bim$CHROM)){
  R2_bim[R2_bim$CHROM==i, "BPcum"] <- R2_bim[R2_bim$CHROM==i, "POS"] + s
  s <- s + max(R2_bim[R2_bim$CHROM==i, "POS"])}

# combine with pvalue
R2_pca_snps_annotated <- data.frame(R2_bim, Score.pval=xR2$pvalues)
R2_pca_snps_annotated$chrompos <- paste(R2_pca_snps_annotated$CHROM, 
                                        R2_pca_snps_annotated$POS, sep="_")

### River 3
# read in bim 
R3_bim <- read.table("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/merge_modified_r3.bim", header=FALSE)
colnames(R3_bim) <- c("CHROM","ID","CM","POS","ALT","REF")

# add row "chrompos"
R3_bim$chrompos <- paste(R3_bim$CHROM, R3_bim$POS, sep="_")
# add "BPcum"
R3_bim$POS <- as.integer(R3_bim$POS)
s <- 0
R3_bim$BPcum <- NA
for(i in unique(R3_bim$CHROM)){
  R3_bim[R3_bim$CHROM==i, "BPcum"] <- R3_bim[R3_bim$CHROM==i, "POS"] + s
  s <- s + max(R3_bim[R3_bim$CHROM==i, "POS"])}

# combine with pvalue
R3_pca_snps_annotated <- data.frame(R3_bim, Score.pval=xR3$pvalues)
R3_pca_snps_annotated$chrompos <- paste(R3_pca_snps_annotated$CHROM, 
                                        R3_pca_snps_annotated$POS, sep="_")
### GEA
# read in bim 
habitat_bim <- read.table("/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/modified_merged_all.bim", header=FALSE)
colnames(habitat_bim) <- c("CHROM","ID","CM","POS","ALT","REF")

# add row "chrompos"
habitat_bim$chrompos <- paste(habitat_bim$CHROM, habitat_bim$POS, sep="_")
# add "BPcum"
habitat_bim$POS <- as.integer(habitat_bim$POS)
s <- 0
habitat_bim$BPcum <- NA
for(i in unique(habitat_bim$CHROM)){
  habitat_bim[habitat_bim$CHROM==i, "BPcum"] <- habitat_bim[habitat_bim$CHROM==i, "POS"] + s
  s <- s + max(habitat_bim[habitat_bim$CHROM==i, "POS"])}

# combine with pvalue
Habitat_pca_snps_annotated <- merge(habitat_bim, assoc_habitat[, c("chrompos", "Score.pval")],
                                    by="chrompos", all.x=TRUE)
Habitat_pca_snps_annotated <- Habitat_pca_snps_annotated[order(Habitat_pca_snps_annotated$CHROM, 
                                                               Habitat_pca_snps_annotated$POS), ]
rownames(Habitat_pca_snps_annotated) <- NULL

### Outlier SNPs 
# combine into single dataframe
annotated_results_temp <- data.frame(BPcum = habitat_bim$BPcum,
                                     CHROM = habitat_bim$CHROM,
                                     POS = habitat_bim$POS,
                                     REF = habitat_bim$REF,
                                     ALT = habitat_bim$ALT,
                                     chrompos = habitat_bim$chrompos)

# Merge by chromosome and position
annotated_results_a <- merge(annotated_results_temp,
                             R1_pca_snps_annotated[,c("chrompos","Score.pval")],
                             by="chrompos", all.x=T)
names(annotated_results_a)[length(names(annotated_results_a))] <- "R1_PCA_pvalue"

annotated_results_b <- merge(annotated_results_a,
                             R2_pca_snps_annotated[,c("chrompos","Score.pval")],
                             by="chrompos", all.x=T)
names(annotated_results_b)[length(names(annotated_results_b))] <- "R2_PCA_pvalue"

annotated_results_c <- merge(annotated_results_b,
                             R3_pca_snps_annotated[,c("chrompos","Score.pval")],
                             by="chrompos", all.x=T)
names(annotated_results_c)[length(names(annotated_results_c))] <- "R3_PCA_pvalue"

annotated_results_d <- merge(annotated_results_c,
                             Habitat_pca_snps_annotated[,c("chrompos","Score.pval")],
                             by="chrompos", all.x=T)
names(annotated_results_d)[length(names(annotated_results_d))] <- "GEA_pvalue"

annotated_results <- annotated_results_d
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

## p-values for genotype association tests
alphaGEA=0.01
# flag top 1% of values 
annotated_results$habitatsig <-ifelse(annotated_results$GEA_pvalue<quantile(annotated_results$GEA_pvalue, alphaGEA, na.rm=T), "outlier", "background")
threshold <- -log10(quantile(annotated_results$GEA_pvalue, 0.01, na.rm=T))
outlier_table <- subset(annotated_results, habitatsig == "outlier")
write.csv(outlier_table, "/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/outlier_gea.csv", row.names = FALSE)


### Outliers across sites/tests
library(VennDiagram)
library(ggplot2)
library(patchwork)

# Urban associated SNPs
#subset by population
R1_pca_SNPs <-  subset(annotated_results, R1sig=="outlier" & !is.na(R1sig))  #River1
R2_pca_SNPs <-  subset(annotated_results, R2sig=="outlier" & !is.na(R2sig))  #River2
R3_pca_SNPs <-  subset(annotated_results, R3sig=="outlier" & !is.na(R3sig)) #River3
GEA_SNPs <-  subset(annotated_results, habitatsig=="outlier" & !is.na(habitatsig)) #GEA

write.csv(R1_pca_SNPs, "/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/outlier_R1.csv", row.names = FALSE)
write.csv(R2_pca_SNPs, "/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/outlier_R2.csv", row.names = FALSE)
write.csv(R3_pca_SNPs, "/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt/outlier_R3.csv", row.names = FALSE)

#intersection of populations
#River1 x River3
R3_R1_pca_SNPs <- intersect(R1_pca_SNPs$chrompos, R3_pca_SNPs$chrompos)  
#River1 x River2
R1_R2_pca_SNPs <- intersect(R1_pca_SNPs$chrompos, R2_pca_SNPs$chrompos) 
#River2 x River3
R3_R2_pca_SNPs <- intersect(R3_pca_SNPs$chrompos, R2_pca_SNPs$chrompos)  
#River1 x GEA
GEA_R1_pca_SNPs <- intersect(R1_pca_SNPs$chrompos, GEA_SNPs$chrompos)
#River2 x GEA
GEA_R2_pca_SNPs <- intersect(R2_pca_SNPs$chrompos, GEA_SNPs$chrompos)
#River3 x GEA
GEA_R3_pca_SNPs <- intersect(R3_pca_SNPs$chrompos, GEA_SNPs$chrompos)

all_PCA_intersect_SNPs <- ((intersect(R3_R1_pca_SNPs, R2_pca_SNPs$chrompos)))
twopop_PCA_SNPs<- unique(c(R3_R1_pca_SNPs, R1_R2_pca_SNPs, R2_pca_SNPs$chrompos)) 
#overlap in all 3 municipalities

#River1 x River2 x GEA
GEA_R1R2 <- intersect(GEA_R1_pca_SNPs, GEA_R2_pca_SNPs)
#River3 x River2 x GEA
GEA_R2R3 <- intersect(GEA_R3_pca_SNPs, GEA_R2_pca_SNPs) 
#River3 x River1 x GEA
GEA_R1R3 <- intersect(GEA_R3_pca_SNPs, GEA_R1_pca_SNPs) 

#SNPs identified by all three PCA and GEA
all_PCA_GEA_intersect_SNPs <- (intersect(GEA_SNPs$chrompos, all_PCA_intersect_SNPs))


SNPlist_chrompos <- list(unique(R1_pca_SNPs$chrompos), unique(R2_pca_SNPs$chrompos),
                         unique(R3_pca_SNPs$chrompos), unique(GEA_SNPs$chrompos),
                         unique(annotated_results[match(R1_R2_pca_SNPs,
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(R3_R1_pca_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(R3_R2_pca_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(all_PCA_intersect_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(GEA_R1_pca_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(GEA_R2_pca_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(GEA_R3_pca_SNPs, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(GEA_R1R2, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(GEA_R2R3, 
                                                        annotated_results$chrompos),"chrompos"]),
                         unique(annotated_results[match(GEA_R1R3, 
                                                        annotated_results$chrompos),"chrompos"]))


names(SNPlist_chrompos) <- c("R1_SNPs", "R2_SNPs", "R3_SNPs","GEA_SNPs", "R1_R2_pca_SNPs", 
                             "R3_R1_pca_SNPs", "R3_R2_pca_SNPs", "all_PCA_intersect_SNPs", 
                             "GEA_R1_pca_SNPs", "GEA_R2_pca_SNPs", "GEA_R3_pca_SNPs", 
                             "GEA_R1R2", "GEA_R2R3", "GEA_R1R3")

## Visualize with Venn diagram
grid.newpage()
Venn_plot <- draw.quad.venn(area1 = nrow(R1_pca_SNPs),
                            area4 = nrow(R2_pca_SNPs),
                            area3 = nrow(R3_pca_SNPs),
                            area2 = nrow(GEA_SNPs),
                            n14 = length(R1_R2_pca_SNPs),
                            n13 = length(R3_R1_pca_SNPs),
                            n12 = length(GEA_R1_pca_SNPs), 
                            n34 = length(R3_R2_pca_SNPs),
                            n24 = length(GEA_R2_pca_SNPs),
                            n23 = length(GEA_R3_pca_SNPs),
                            n134 = length(all_PCA_intersect_SNPs),
                            n124 = length(GEA_R1R2), 
                            n123 = length(GEA_R1R3),
                            n234 = length(GEA_R2R3),
                            n1234 = length(all_PCA_GEA_intersect_SNPs), 
                            category = c("PCA-PD", "GEA", "PCA-YP", "PCA-MH"),
                            fill = NULL,
                            lty = "solid")

grid.newpage()
draw.triple.venn(area1 = nrow(R1_pca_SNPs),
                 area2 = nrow(R2_pca_SNPs),
                 area3 = nrow(R3_pca_SNPs),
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
#write.csv(pcadapt.parallel, file = "/Users/yangziyu/Desktop/Urban Parallel Adaptation/pcadapt.parallel.csv")

max_len <- max(length(GEA_R1R2), length(GEA_R1R3))
gea.parallel <- data.frame(
  GEA_R1R2 = c(GEA_R1R2, rep(NA, max_len - length(GEA_R1R2))),
  GEA_R1R3 = c(GEA_R1R3, rep(NA, max_len - length(GEA_R1R3))))
#write.csv(gea.parallel, file = "/Users/yangziyu/Desktop/Urban Parallel Adaptation/gea.parallel.csv")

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

## Manhattan plots by Municipality
# River Pudong
R1_pca_manhattan <- ggplot(annotated_results, aes(x = BPcum, y = -log10(R1qval) )) + 
  geom_point(alpha = 1, size = 2, color="#BDBBBB") +
  geom_point(data=annotated_results[match(SNPlist_chrompos$R1_R2_pca_SNPs,annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(R1qval)), shape=21, fill="#CCE5FF", color="black", size=2, stroke = 0.2) + 
  geom_point(data=annotated_results[match(SNPlist_chrompos$R3_R1_pca_SNPs,annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(R1qval)), shape=21, fill="#CCE5FF", color="black", size=2, stroke = 0.2) + 
  geom_point(data=annotated_results[match(SNPlist_chrompos$all_PCA_intersect_SNPs,annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(R1qval)), shape=21, fill="#0000FF", color="black", size=2, stroke = 0.2) + 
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
             aes(x=BPcum, y=-log10(R2qval)), shape=21, fill="#CCE5FF", color="black", size=2, stroke = 0.2) + 
  geom_point(data=annotated_results[match(SNPlist_chrompos$R3_R2_pca_SNPs,annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(R2qval)), shape=21, fill="#CCE5FF", color="black", size=2, stroke = 0.2) + 
  geom_point(data=annotated_results[match(SNPlist_chrompos$all_PCA_intersect_SNPs,annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(R2qval)), shape=21, fill="#0000FF", color="black", size=2, stroke = 0.2) + 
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
             aes(x=BPcum, y=-log10(R3qval)), shape=21, fill="#CCE5FF", color="black", size=2, stroke = 0.2) + 
  geom_point(data=annotated_results[match(SNPlist_chrompos$R3_R2_pca_SNPs, annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(R3qval)), shape=21, fill="#CCE5FF", color="black", size=2, stroke = 0.2) + 
  geom_point(data=annotated_results[match(SNPlist_chrompos$all_PCA_intersect_SNPs, annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(R3qval)), shape=21, fill="#0000FF", color="black", size=2, stroke = 0.2) + 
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

# GEA
GEA_manhattan <-  ggplot(annotated_results, aes(x = BPcum, y = -log10(GEA_pvalue) )) + 
  geom_point(alpha = 1, size =2, color="#BDBBBB") +
  geom_point(data=annotated_results[match(SNPlist_chrompos$GEA_R1R2, annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(GEA_pvalue)), shape=21, fill="#F0E442", color="black", size=2, stroke = 0.2) +
  geom_point(data=annotated_results[match(SNPlist_chrompos$GEA_R1R3, annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(GEA_pvalue)), shape=21, fill="#F0E442", color="black", size=2, stroke = 0.2) +
  geom_point(data=annotated_results[match(SNPlist_chrompos$GEA_R2R3, annotated_results$chrompos),], 
             aes(x=BPcum, y=-log10(GEA_pvalue)), shape=21, fill="#F0E442", color="black", size=2, stroke = 0.2) + 
  labs(x = NULL,  y = "-log10(p-value)") +   theme_minimal() +
  theme( legend.position = "none", panel.border = element_blank(),
         panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
         axis.text = element_text(colour = "black"), 
         axis.title = element_text(colour = "black")  ) +
  geom_hline(yintercept = threshold, lty="dotted") +
  coord_cartesian(ylim = c(0, max(-log10(annotated_results$GEA_pvalue), na.rm = TRUE) * 1.05)) +
  scale_x_continuous(breaks=chrombreaks,
                     labels=c("1","2","3","4","5","6","7","8", 
                              "9","10","11","12","13","14","15",
                              "16","17","18","19","20","21","22",
                              "23","24",""))
GEA_manhattan

all_GEA_manhattan <-  ggplot(annotated_results,
                            aes(x = BPcum, y = -log10(GEA_pvalue) )) + 
  geom_point(alpha = 1, size =1.5, color="#BDBBBB") +
  geom_point(data = annotated_results[annotated_results$habitatsig == "outlier" & 
                                              !is.na(annotated_results$habitatsig),],
             aes(x = BPcum, y = -log10(GEA_pvalue)), 
             color = "springgreen2", size = 1.5) +
  labs(x = NULL,  y = "-log10(p-value)") +   theme_minimal() +
  theme( legend.position = "none", panel.border = element_blank(),
         panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
         axis.text = element_text(colour = "black"), 
         axis.title = element_text(colour = "black")  ) + 
  geom_hline(yintercept = threshold, lty="dotted") +
  scale_x_continuous(breaks=chrombreaks, 
                     labels=c("1","2","3","4","5","6","7","8", 
                              "9","10","11","12","13","14","15",
                              "16","17","18","19","20","21","22",
                              "23","24",""))
all_GEA_manhattan  

# plot together with patchwork
R1_pca_manhattan / R2_pca_manhattan / R3_pca_manhattan
R1_pca_manhattan / R2_pca_manhattan / R3_pca_manhattan / GEA_manhattan
Manhattan_plot=R1_pca_manhattan / R2_pca_manhattan / R3_pca_manhattan / GEA_manhattan

### GEA analysis
## Genotype-environment association test (GEA)
library(GENESIS)
library(GWASTools)
library(SNPRelate)
library(SeqVarTools)
library(dplyr)

# Read in and prepare data
cat("Loading data...\n")
popdata <- read.csv("/Users/yangziyu/Desktop/Urban Parallel Adaptation/habitat_population_data.csv", header=T)
mydat <- data.frame(popdata)
names(mydat)[1] <- "scanID"
mydat$muni <- as.factor(mydat$muni)
scanAnnot <- ScanAnnotationDataFrame(mydat)
mydat2 <- mydat
mydat2$sample.id <- mydat2$scanID
cat("Data loaded!\n")

cat("Step 1: Converting BED to GDS...\n")
snpgdsBED2GDS(bed.fn = "/Users/yangziyu/Desktop/Urban Parallel Adaptation/modified_maf0.05_maxmissing0.9_DP5_snps.bed",
              bim.fn = "/Users/yangziyu/Desktop/Urban Parallel Adaptation/modified_maf0.05_maxmissing0.9_DP5_snps.bim",
              fam.fn = "/Users/yangziyu/Desktop/Urban Parallel Adaptation/modified_maf0.05_maxmissing0.9_DP5_snps.fam",
              out.gdsfn = "/Users/yangziyu/Desktop/Urban Parallel Adaptation/genotype.gds",
              cvt.chr="char")
cat("Step 1 done!\n")

cat("Step 2: Converting to SeqArray GDS...\n")
showfile.gds(closeall=TRUE)
SeqArray::seqSNP2GDS("/Users/yangziyu/Desktop/Urban Parallel Adaptation/genotype.gds", 
                     "/Users/yangziyu/Desktop/Urban Parallel Adaptation/geno_seqarray.gds")
cat("Step 2 done!\n")

cat("Step 3: Building GRM...\n")
showfile.gds(closeall=TRUE)
geno <- GdsGenotypeReader(filename = "/Users/yangziyu/Desktop/Urban Parallel Adaptation/genotype.gds")
genoData <- GenotypeData(geno)
pheno_genoData <- GenotypeData(geno, scanAnnot = scanAnnot)
mypcair <- pcair(pheno_genoData)
cat("PC-AiR done!\n")

pheno_genoData_grm <- GenotypeBlockIterator(pheno_genoData)
mypcrel <- pcrelate(pheno_genoData_grm, pcs = mypcair$vectors[,1,drop=FALSE],
                    training.set = mypcair$unrels)
grm <- pcrelateToMatrix(mypcrel)
cat("Step 3 done!\n")

cat("Step 4: Setting up sliding window...\n")
mydat2_annotated <- as(mydat2, "AnnotatedDataFrame")
showfile.gds(closeall=TRUE)
scanAnnot_slidingwindow <- SeqVarData("/Users/yangziyu/Desktop/Urban Parallel Adaptation/geno_seqarray.gds", 
                                      mydat2_annotated)
genoIterator_sliding <- SeqVarWindowIterator(scanAnnot_slidingwindow,
                                             windowSize=100000, windowShift=50000)
cat("Step 4 done!\n")

cat("Step 5: Fitting null model...\n")
nullmod_habitat <- fitNullModel(scanAnnot, outcome = "binary_habitat",
                                covars = "muni",
                                cov.mat = grm,
                                family = binomial)
cat("Step 5 done!\n")

cat("Step 6: Running association test...\n")
assoc_habitat <- assocTestSingle(genoIterator_sliding, null.model = nullmod_habitat)
assoc_habitat <- unique(assoc_habitat)
cat("Step 6 done!\n")

cat("Saving results...\n")
write.csv(assoc_habitat, "/Users/yangziyu/Desktop/Urban Parallel Adaptation/assoc_habitat.csv", row.names=FALSE)
cat("All done!\n")