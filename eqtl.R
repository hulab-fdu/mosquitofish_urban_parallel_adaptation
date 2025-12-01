library(data.table)
library(dplyr)

# explore association between SNPs and CpGs
### make a matrix of Cpg
perc.meth.sites <- fread("D:/yzy/eqtl/persent_methylation.csv", data.table = FALSE)
cpg=data.frame(perc.meth.sites)
cpg[,1] <- gsub("\\.deduplicated\\.bismark\\.cov\\.gz$", "", cpg[,1])
colnames(cpg) <- sub("^(.*?\\.\\d+)\\.(\\d+)\\.\\2$", "\\1_\\2", colnames(cpg))
cpg <- t(cpg)
cpg <- data.frame(cpg)
cpg <- rownames_to_column(cpg, var = "chrpos")
colnames(cpg) <- cpg[1, ]
cpg <- cpg[-1, ] 
colnames(cpg)[1] <- "chrpos"
#write.csv (cpg, file ="D:/yzy/eqtl/chrpos_persent_methylation.csv")

parallel_river12 <- read.csv("D:/yzy/eqtl/parallel_river12.csv")
cpg_parallel_river12 <- semi_join(cpg, parallel_river12, by = "chrpos")
parallel_river13 <- read.csv("D:/yzy/eqtl/parallel_river13.csv")
cpg_parallel_river13 <- semi_join(cpg, parallel_river13, by = "chrpos")
parallel_river23 <- read.csv("D:/yzy/eqtl/parallel_river23.csv")
cpg_parallel_river23 <- semi_join(cpg, parallel_river23, by = "chrpos")
                                  
cpg_parallel <- rbind(cpg_parallel_river12, cpg_parallel_river13, cpg_parallel_river23)
cpg_parallel <- cpg_parallel[!duplicated(cpg_parallel$chrpos), ]
rownames(cpg_parallel) <- cpg_parallel[, 1]
cpg_parallel <- cpg_parallel[, -1]
cpg_parallel <- cpg_parallel[, snps_cols]

cpg_parallel[] <- lapply(cpg_parallel, function(x) {as.numeric(as.character(x)) / 10000})
cpg_parallel$CpGid=rownames(cpg_parallel)
cpg_parallel=cpg_parallel[,c(60, 1:59)]
#write.table(cpg_parallel, "D:/yzy/eqtl/cpg.txt", row.names = F, sep = "\t", quote = F)

#### Second, make a matrix of snp-------
snps=read.table("D:/yzy/eqtl/all_snp.012", row.names = 1) # 28536 SNPs
snps_pos=read.table("D:/yzy/eqtl/all_snp.012.pos")
snps_pos=paste(snps_pos$V1, snps_pos$V2, sep = "_")

snps_ind=read.table("D:/yzy/eqtl/all_snp.012.indv")
snps_ind$V1=as.character(snps_ind$V1)
rownames(snps)=snps_ind$V1
colnames(snps)=snps_pos

snps=data.frame(t(snps))
snps$snpid=rownames(snps)
snps=snps[,c(60, 1:59)]
snps[snps==-1]=NA
#write.table(snps, "D:/yzy/eqtl/snps.txt", row.names = F, sep = "\t", quote = F) # 28536 SNPs

#### Last make a matrix of covariate(s)
covariate=read.table("D:/yzy/eqtl/covariate.txt", header = TRUE)
covariate_t <- as.data.frame(t(covariate))
colnames(covariate_t) <- covariate_t[1, ]
covariate_t <- covariate_t[-1, ]  
covariate_t$River <- as.factor(covariate_t$River)
covariate_t$Habitat <- as.factor(covariate_t$Habitat)
covariate <- as.data.frame(t(covariate_t))
covariate$Lable=rownames(covariate)
covariate=covariate[,c(60, 1:59)]
#write.table(covariate, "D:/yzy/eqtl/covariate.txt", row.names = F, sep = "\t", quote = F)


library(MatrixEQTL)
base.dir = "D:/yzy/eqtl/"
useModel = modelLINEAR
SNP_file_name = paste(base.dir, "snps.txt", sep="")
meth_file_name = paste(base.dir, "cpg.txt", sep="")
covariates_file_name = paste(base.dir, "covariate.txt", sep="") 
output_file_name = paste(base.dir, "output.txt", sep="") 
pvOutputThreshold = 1
errorCovariance = as.numeric()

snps = SlicedData$new();
snps$fileDelimiter = "\t";      # the TAB character
snps$fileOmitCharacters = "NA"; # denote missing values;
snps$fileSkipRows = 1;          # one row of column labels
snps$fileSkipColumns = 1;       # one column of row labels
snps$fileSliceSize = 30000;     # read file in pieces of 30,000 rows, adjust this number to a larger number than the number of your snps
snps$LoadFile(SNP_file_name)    # 28536 SNPs

meth.qtl = SlicedData$new();
meth.qtl$fileDelimiter = "\t";      # the TAB character
meth.qtl$fileOmitCharacters = "NA"; # denote missing values;
meth.qtl$fileSkipRows = 1;          # one row of column labels
meth.qtl$fileSkipColumns = 1;       # one column of row labels
meth.qtl$fileSliceSize = 2000;   # read file in pieces of 2,000 rows, this number can be adjusted. Make sure this number is larger than the number of genes/exons/introns in your analysis
meth.qtl$LoadFile(meth_file_name)   # 1196 CpGs

cvrt = SlicedData$new();
cvrt$fileDelimiter = "\t";      # the TAB character
cvrt$fileOmitCharacters = "NA"; # denote missing values;
cvrt$fileSkipRows = 1;          # one row of column labels
cvrt$fileSkipColumns = 1;       # one column of row labels
cvrt$fileSliceSize = 10;        # read file in pieces of 10 rows, this number can be adjusted. Make sure this number is larger than the number of covariates in your analysis
cvrt$LoadFile(covariates_file_name)

me = Matrix_eQTL_engine(
  snps = snps,
  gene = meth.qtl,
  cvrt = cvrt,
  output_file_name = output_file_name,
  pvOutputThreshold = pvOutputThreshold,
  useModel = useModel,
  verbose = TRUE,
  pvalue.hist = 100,
  min.pv.by.genesnp = FALSE,
  noFDRsaveMemory = T) 

plot(me)

output <- fread("D:/yzy/eqtl/output.txt", sep = "\t", skip = 1)
#output=read.table("D:/yzy/eqtl/output.txt", sep = "\t", skip = 1)
colnames(output)=c("SNP", "CpG", "beta", "t-stat", "p-value")
output$BH=p.adjust(output$`p-value`, method = "BH", n = length(output$`p-value`))
p.adjust=5e-8/1196 # replace 1196 to the # of genes/exons/introns 
output.sig=output[output$BH<p.adjust,] 
nrow(output.sig) # 990 sig mQTL

write.table(output.sig, "D:/yzy/eqtl/sig.meqtl.txt", sep = "\t", quote = F)

library(tidyr)
output.sig$SNP <- sub("^(.*?_.*?)_(.*)$", "\\1,\\2", output.sig$SNP)
output.sig$CpG <- sub("^(.*?_.*?)_(.*)$", "\\1,\\2", output.sig$CpG)
output.sig=separate(data = output.sig, col = SNP, into = c("snp_chr", "snp_start"), sep = ",")
output.sig=separate(data = output.sig, col = CpG, into = c("cpg_chr", "cpg_start"), sep = ",")

output.sig$CpG=paste(output.sig$cpg_chr, output.sig$cpg_start, sep = ",")
length(unique(output.sig$CpG)) # 6 unique CpGs in sig meQTLs
output.sig$SNP=paste(output.sig$snp_chr, output.sig$snp_start, sep = ",")
length(unique(output.sig$SNP)) # 990 unique SNPs in sig meQTLs

output.sig$cis_trans=ifelse(output.sig$snp_chr==output.sig$cpg_chr & abs(as.numeric(output.sig$snp_start)-as.numeric(output.sig$cpg_start))<1000000, "cis", "trans")
nrow(output.sig[output.sig$cis_trans=="cis",]) # 242 cis
nrow(output.sig[output.sig$cis_trans=="trans",]) # 748 trans
output.sig$site=paste(output.sig$snp_chr, output.sig$snp_start, sep = " ")
output.sig.cis <- output.sig %>% filter(cis_trans == "cis")

setDT(output)
output$SNP <- sub("^(.*?_.*?)_(.*)$", "\\1,\\2", output$SNP)
output$CpG <- sub("^(.*?_.*?)_(.*)$", "\\1,\\2", output$CpG)
output[, c("snp_chr", "snp_start") := tstrsplit(SNP, ",")]
output[, c("cpg_chr", "cpg_start") := tstrsplit(CpG, ",")]
output[, cis_trans := ifelse(snp_chr == cpg_chr & abs(as.numeric(snp_start) - as.numeric(cpg_start)) < 1e6,"cis", "trans")]
output.cis <- output %>% filter(cis_trans == "cis")

write.csv(output.sig.cis, "D:/yzy/eqtl/output_sig_cis.csv", row.names = FALSE)
write.csv(output.cis, "D:/yzy/eqtl/output_cis.csv", row.names = FALSE)

# Test the significance of NC_057869.1, NC_057873.1 and NC_057879.1
cis_counts <- c(221, 20, 1)
bg_counts <-c(4471, 4684, 7459)
tbl <- rbind(cis_counts, bg_counts)
rownames(tbl) <- c("cis", "background")
chisq.test(tbl)
chr <- c("NC_057869.1","NC_057873.1","NC_057879.1")

pvals <- odds <- numeric(3)
for(i in 1:3){
  cis_in_chr <- cis_counts[i]
  cis_not_chr <- sum(cis_counts) - cis_in_chr
  bg_in_chr <- bg_counts[i]
  bg_not_chr <- sum(bg_counts) - bg_in_chr
  ft <- fisher.test(matrix(c(cis_in_chr, cis_not_chr, bg_in_chr, bg_not_chr),
                           nrow=2, byrow=TRUE))
  pvals[i] <- ft$p.value
  odds[i] <- ft$estimate
}
p.adjust(pvals,"fdr")
data.frame(chr, cis_counts, bg_counts, odds, pvals, FDR=p.adjust(pvals,"fdr"))
#chr cis_counts bg_counts         odds        pvals          FDR
#1 NC_057869.1        221      4471 28.577540599 5.278183e-98 1.583455e-97
#2 NC_057873.1         20      4684  0.229457914 2.905711e-14 2.905711e-14
#3 NC_057879.1          1      7459  0.005111949 2.508262e-60 3.762393e-60



###Plot the result
library(ggplot2)

output.cis$pair <- paste(output.cis$SNP, output.cis$CpG, sep = ",")
output.sig.cis$pair <- paste(output.sig.cis$SNP, output.sig.cis$CpG, sep = ",")
output.cis$color <- ifelse(output.cis$pair %in% output.sig.cis$pair, "red", "background")
output.cis$logp <- -log10(output.cis$`BH`)
#output=separate(data = output, col = SNP, into = c("chr", "pos"), sep = ",")
chr_levels <- unique(output.cis$snp_chr)
chr_map <- setNames(seq_along(chr_levels), chr_levels)
output.cis$chr_simple <- chr_map[output.cis$snp_chr]

pcadapt <- read.csv("D:/yzy/eqtl/pcadapt.csv")
pcadapt$pcadapt <- sub("^(.*?_.*?)_(.*)$", "\\1,\\2", pcadapt$pcadapt)
common_snps <- output.sig.cis[output.sig.cis$SNP %in% pcadapt$pcadapt, ] #0 common snps

cis <- ggplot(output.cis, aes(x=chr_simple, y = logp, color = color))+ 
              theme_minimal() +
              geom_jitter(data = subset(output.cis, color == "background"), aes(color = color), size = 1) + 
              geom_jitter(data = subset(output.cis, color == "red"), aes(color = color), size = 1) +
              theme(legend.position = "none", axis.text.x = element_text(angle = 60, hjust = 1)) + 
              scale_y_continuous(expand = c(0, 0), limits = c(0,20)) + 
              geom_hline(yintercept = -log10(4.180602e-11), lty = "dashed") + 
              #geom_hline(yintercept = mean(load.rda.pri[,1]) - 3 * sd(load.rda.pri[,1]), lty = "dashed") +
              #geom_hline(yintercept = 0, lty = "solid") + 
              scale_x_discrete(limits = as.character(1:23), labels = 1:23)+ 
              scale_color_manual(values = c("background" = "gray", "red" = "red")) 
              #labs(y = "RDA1 loadings")
  
cis


