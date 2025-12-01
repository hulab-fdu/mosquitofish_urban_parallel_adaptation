library(methylKit)
library(graphics)
library(GenomicRanges)
library(IRanges)
library(mixtools)
library(data.table)
library(VennDiagram)
library(DescTools)

directory="D:/yzy/WGBS.cov/COV/"
filenames=list.files(path=directory, full.names=TRUE)
filenames=as.list(filenames)
names=list.files(path=directory)
names=gsub("\\.deduplicated\\.bismark\\.cov$", "", names)
names=as.list(names)

# Metadata for all samples
treatment <- c(rep(1, 30), rep(0, 29))
my.methRaw=methRead(location = filenames,
                    sample.id = names,
                    assembly = "SWU_Gaff",
                    pipeline = 'bismarkCoverage',
                    context = "CpG",
                    treatment = treatment, 
                    mincov = 5)

# filter dataset for minimum coverage = 5 and remove the 99.9th percentile
filtered.my.methRaw = filterByCoverage(my.methRaw, 
                                       lo.count=5,
                                       lo.perc = NULL,
                                       hi.count = NULL,
                                       hi.perc = 99.9)

# normalize read coverages between samples to avoid bias introduced by systematically more sequnenced sameples
normalized.myobj=normalizeCoverage(filtered.my.methRaw, method="median")

# merging samples (step should be saved)------
meth.all=unite(normalized.myobj, destrand = F, mc.cores = 8)

#save(meth.all, file = "D:/yzy/WGBS.cov/diffmeth_mosquitofish.RData")
#load("D:/yzy/WGBS.cov/diffmeth_mosquitofish.RData")

#Exclude SNPs for methylation analyses
bed_to_granges <- function(file){
  df <- read.table(file,
                   header=F,
                   stringsAsFactors=F)
  
  if(length(df) > 6){
    df <- df[,-c(7:length(df))]
  }
  
  if(length(df)<3){
    stop("File has less than 3 columns")
  }
  
  header <- c('chr','start','end','id','score','strand')
  names(df) <- header[1:length(names(df))]
  
  if('strand' %in% colnames(df)){
    df$strand <- gsub(pattern="[^+-]+", replacement = '*', x = df$strand)
  }
  
  if(length(df)==3){
    gr <- with(df, GRanges(chr, IRanges(start, end)))
  } else if (length(df)==4){
    gr <- with(df, GRanges(chr, IRanges(start, end), id=id))
  } else if (length(df)==5){
    gr <- with(df, GRanges(chr, IRanges(start, end), id=id, score=score))
  } else if (length(df)==6){
    gr <- with(df, GRanges(chr, IRanges(start, end), id=id, score=score, strand=strand))
  }
  return(gr)
}

# The C/T and A/G location is produced before purging high LD sites load CT SNPs and duplicate column and save as bedfile, result_pat_C_T_maf.bed
CT_maf= read.csv(file="D:/yzy/WGBS.cov/result_pat_C_T.txt", sep="\t", header=FALSE)
CT_maf = cbind(CT_maf,V3=rep(CT_maf$V2))
write.table(CT_maf,file="D:/yzy/WGBS.cov/result_pat_C_T_mafSTARTEND.bed",row.names = FALSE,quote = FALSE,sep="\t", col.names = FALSE)
blacklist_CT_bed<- bed_to_granges(file="D:/yzy/WGBS.cov/result_pat_C_T_mafSTARTEND.bed")

# load GA SNPs and duplicate column and save as bedfile, result_pat_G_A_maf.bed 
AG_maf= read.csv(file="D:/yzy/WGBS.cov/result_pat_G_A.txt", sep="\t", header=FALSE)
AG_maf = cbind(AG_maf,V3=rep(AG_maf$V2))
write.table(AG_maf,file="D:/yzy/WGBS.cov/result_pat_G_A_mafSTARTEND.bed",row.names = FALSE,quote = FALSE,sep="\t", col.names = FALSE)
blacklist_GA_bed<- bed_to_granges(file="D:/yzy/WGBS.cov/result_pat_G_A_mafSTARTEND.bed")

####  remove ChrM
blacklist_CT_bed_without_ChrM<- blacklist_CT_bed[!seqnames(blacklist_CT_bed) == 'NC_004388.1']
blacklist_GA_bed_without_ChrM<- blacklist_GA_bed[!seqnames(blacklist_GA_bed) == 'NC_004388.1']

# interesect bedfile and unite-file
#### create overlap --> these positions are corrected for CT SNPs
unite_norm_5x_GRanges <- as(meth.all, "GRanges")
Overlap_CT=unite_norm_5x_GRanges[countOverlaps(unite_norm_5x_GRanges, blacklist_CT_bed_without_ChrM) == 0L]
meth.1=makeMethylDB(meth.all,"methylBaseDB")
unite_norm_5x_CT <- selectByOverlap(meth.1, granges(Overlap_CT))

# make methylkit database
objDB_CT=makeMethylDB(unite_norm_5x_CT,"methylBaseDB")

##### create overlap --> these positions are corrected for GA SNPs
unite_norm_5x_CT_GRanges <- as(unite_norm_5x_CT,"GRanges")
Overlap_GA=unite_norm_5x_CT_GRanges[countOverlaps(unite_norm_5x_CT_GRanges, blacklist_GA_bed_without_ChrM) == 0L] #strand
unite_norm_5x_CT_GA <- selectByOverlap(objDB_CT, Overlap_GA)
save(unite_norm_5x_CT_GA,file = "D:/yzy/WGBS.cov/unite_norm_5x_CT_GA.Rdata")

#remove sex chr.
unite_norm_5x_CT_GA_Granges <- as(unite_norm_5x_CT_GA,"GRanges")
unite_norm_5x_CT_GA_Granges_nosex <- unite_norm_5x_CT_GA_Granges[!seqnames(unite_norm_5x_CT_GA_Granges) == 'NC_057868.1']

unite_norm_5x_CT_GA_DB=makeMethylDB(unite_norm_5x_CT_GA,"methylBaseDB")
unite_norm_5x_CT_GA_nosex_DB <- selectByOverlap(unite_norm_5x_CT_GA_DB,unite_norm_5x_CT_GA_Granges_nosex)
save(unite_norm_5x_CT_GA_nosex_DB,file = "D:/yzy/WGBS.cov/unite_norm_5x_CT_GA_nosex_DB.Rdata")

all_cpg<-getData(unite_norm_5x_CT_GA_nosex_DB)
all_cpg861759=all_cpg[,1:3]
write.table(all_cpg861759, "D:/yzy/WGBS.cov/all_cpg.bed", sep = "\t", row.names = F, col.names = F, quote = F)

#Transpose the group order of the chr
unite_norm_5x_CT_GA_nosex_DB_transposed <- t(unite_norm_5x_CT_GA_nosex_DB)
write.csv (unite_norm_5x_CT_GA_nosex_DB_transposed, file ="D:/yzy/WGBS.cov/trans_methylation.csv")
#change data to % of C-methy
meth.rda=regionCounts(meth.all, regions = as(unite_norm_5x_CT_GA_nosex_DB,"GRanges"))
perc.meth.rda=percMethylation(meth.rda, rowids = TRUE)

#write.xlsx(perc.meth.rda,file = path)
A <-data.frame(perc.meth.rda)
A <- t(A)
write.csv (A, file ="D:/yzy/WGBS.cov/persent_methylation.csv")

### Using Methykit to identify DMS in pairwise comparisons
## River 1
# Extract river1 samples for max differential methylation analysis
meth.river1=reorganize(unite_norm_5x_CT_GA_nosex_DB, 
                       sample.ids = c("R1_1_LGA.deduplicated.bismark.cov.gz","R1_10_LGA.deduplicated.bismark.cov.gz","R1_2_LGA.deduplicated.bismark.cov.gz",
                                      "R1_3_LGA.deduplicated.bismark.cov.gz","R1_4_LGA.deduplicated.bismark.cov.gz","R1_5_LGA.deduplicated.bismark.cov.gz", 
                                      "R1_6_LGA.deduplicated.bismark.cov.gz","R1_7_LGA.deduplicated.bismark.cov.gz","R1_8_LGA.deduplicated.bismark.cov.gz",
                                      "R1_9_LGA.deduplicated.bismark.cov.gz","U1_1_LGA.deduplicated.bismark.cov.gz","U1_10_LGA.deduplicated.bismark.cov.gz",
                                      "U1_2_LGA.deduplicated.bismark.cov.gz","U1_3_LGA.deduplicated.bismark.cov.gz","U1_4_LGA.deduplicated.bismark.cov.gz",
                                      "U1_5_LGA.deduplicated.bismark.cov.gz","U1_6_LGA.deduplicated.bismark.cov.gz","U1_7_LGA.deduplicated.bismark.cov.gz",
                                      "U1_8_LGA.deduplicated.bismark.cov.gz","U1_9_LGA.deduplicated.bismark.cov.gz"), 
                       treatment = c(0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1))

# Calculate differential methylation between treatment and control for each CpG site 
myDiff.river1=calculateDiffMeth(meth.river1, mc.cores = 5)

# select differentially methylated bases based on q-value-----
## get hyper methylated bases
myDiff0p.hyper.river1=getMethylDiff(myDiff.river1,difference=0,qvalue=0.05,type="hyper")

# get hypo methylated bases
myDiff0p.hypo.river1=getMethylDiff(myDiff.river1,difference=0,qvalue=0.05,type="hypo")

# get all differentially methylated bases, and the number of differential methlylated bases
myDiff0p.river1=getMethylDiff(myDiff.river1,difference=0,qvalue=0.05)
nrow(myDiff0p.river1) 
write.table(myDiff0p.river1,file = "diffmeth_river1.txt", sep = "\t", row.names = F, col.names = T, quote = F)

## River 2
# Extract river2 samples for max differential methylation analysis
meth.river2=reorganize(unite_norm_5x_CT_GA_nosex_DB, 
                       sample.ids = c("R2_1_1_LGA.deduplicated.bismark.cov.gz","R2_1_10_LGA.deduplicated.bismark.cov.gz","R2_1_12_LGA.deduplicated.bismark.cov.gz",
                                      "R2_1_13_LGA.deduplicated.bismark.cov.gz","R2_1_2_LGA.deduplicated.bismark.cov.gz","R2_1_3_LGA.deduplicated.bismark.cov.gz", 
                                      "R2_1_5_LGA.deduplicated.bismark.cov.gz","R2_1_6_LGA.deduplicated.bismark.cov.gz","R2_1_8_LGA.deduplicated.bismark.cov.gz",
                                      "R2_1_9_LGA.deduplicated.bismark.cov.gz","U2_1_LGA.deduplicated.bismark.cov.gz","U2_10_LGA.deduplicated.bismark.cov.gz",
                                      "U2_2_LGA.deduplicated.bismark.cov.gz","U2_3_LGA.deduplicated.bismark.cov.gz","U2_4_LGA.deduplicated.bismark.cov.gz",
                                      "U2_5_LGA.deduplicated.bismark.cov.gz","U2_6_LGA.deduplicated.bismark.cov.gz","U2_8_LGA.deduplicated.bismark.cov.gz",
                                      "U2_9_LGA.deduplicated.bismark.cov.gz"), 
                       treatment = c(0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1))

# Calculate differential methylation between treatment and control for each CpG site 
myDiff.river2=calculateDiffMeth(meth.river2, mc.cores = 5)

# select differentially methylated bases based on q-value-----
## get hyper methylated bases
myDiff0p.hyper.river2=getMethylDiff(myDiff.river2,difference=0,qvalue=0.05,type="hyper")

# get hypo methylated bases
myDiff0p.hypo.river2=getMethylDiff(myDiff.river2,difference=0,qvalue=0.05,type="hypo")

# get all differentially methylated bases, and the number of differential methlylated bases
myDiff0p.river2=getMethylDiff(myDiff.river2,difference=0,qvalue=0.05)
nrow(myDiff0p.river2) 
write.table(myDiff0p.river2,file = "diffmeth_river2.txt", sep = "\t", row.names = F, col.names = T, quote = F)

## River 3
# Extract river3 samples for max differential methylation analysis
meth.river3=reorganize(unite_norm_5x_CT_GA_nosex_DB, 
                       sample.ids = c("R3_1_1_LGA.deduplicated.bismark.cov.gz","R3_1_10_LGA.deduplicated.bismark.cov.gz","R3_1_11_LGA.deduplicated.bismark.cov.gz",
                                      "R3_1_3_LGA.deduplicated.bismark.cov.gz","R3_1_4_LGA.deduplicated.bismark.cov.gz","R3_1_5_LGA.deduplicated.bismark.cov.gz", 
                                      "R3_1_6_LGA.deduplicated.bismark.cov.gz","R3_1_7_LGA.deduplicated.bismark.cov.gz","R3_1_8_LGA.deduplicated.bismark.cov.gz",
                                      "R3_1_9_LGA.deduplicated.bismark.cov.gz","U3_1_LGA.deduplicated.bismark.cov.gz","U3_10_LGA.deduplicated.bismark.cov.gz",
                                      "U3_2_LGA.deduplicated.bismark.cov.gz","U3_3_LGA.deduplicated.bismark.cov.gz","U3_4_LGA.deduplicated.bismark.cov.gz",
                                      "U3_5_LGA.deduplicated.bismark.cov.gz","U3_6_LGA.deduplicated.bismark.cov.gz","U3_7_LGA.deduplicated.bismark.cov.gz",
                                      "U3_8_LGA.deduplicated.bismark.cov.gz","U3_9_LGA.deduplicated.bismark.cov.gz"), 
                       treatment = c(0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1))

# Calculate differential methylation between treatment and control for each CpG site 
myDiff.river3=calculateDiffMeth(meth.river3, mc.cores = 5)

# select differentially methylated bases based on q-value-----
## get hyper methylated bases
myDiff0p.hyper.river3=getMethylDiff(myDiff.river3,difference=0,qvalue=0.05,type="hyper")

# get hypo methylated bases
myDiff0p.hypo.river3=getMethylDiff(myDiff.river3,difference=0,qvalue=0.05,type="hypo")

# get all differentially methylated bases, and the number of differential methlylated bases
myDiff0p.river3=getMethylDiff(myDiff.river3,difference=0,qvalue=0.05)
nrow(myDiff0p.river3) 
write.table(myDiff0p.river3,file = "diffmeth_river3.txt", sep = "\t", row.names = F, col.names = T, quote = F)

## Plot a venn plot on the DMCs in different rivers
load("D:/yzy/WGBS.cov/myDiff0p.river1.Rdata")
load("D:/yzy/WGBS.cov/myDiff0p.river2.Rdata")
load("D:/yzy/WGBS.cov/myDiff0p.river3.Rdata")

# Get the chrpos 
myDiff0p.river1 <- data.frame(myDiff0p.river1)
myDiff0p.river1$chrpos <- paste(myDiff0p.river1$chr, myDiff0p.river1$start, sep = "_")

myDiff0p.river2 <- data.frame(myDiff0p.river2)
myDiff0p.river2$chrpos <- paste(myDiff0p.river2$chr, myDiff0p.river2$start, sep = "_")

myDiff0p.river3 <- data.frame(myDiff0p.river3)
myDiff0p.river3$chrpos <- paste(myDiff0p.river3$chr, myDiff0p.river3$start, sep = "_")

chrpos_river1 <- myDiff0p.river1$chrpos
chrpos_river2 <- myDiff0p.river2$chrpos
chrpos_river3 <- myDiff0p.river3$chrpos
chrpos_river12 <- Reduce(intersect, list(chrpos_river1, chrpos_river2))
chrpos_river13 <- Reduce(intersect, list(chrpos_river1, chrpos_river3))
chrpos_river23 <- Reduce(intersect, list(chrpos_river2, chrpos_river3))
chrpos_river123 <- Reduce(intersect, list(chrpos_river1, chrpos_river2, chrpos_river3))

all_chrpos <- data.frame(value = c(chrpos_river12, chrpos_river13, chrpos_river23, chrpos_river123))
all_chrpos <- unique(all_chrpos)
write.csv(all_chrpos, "D:/yzy/WGBS.cov/sig_cpg.csv", row.names = F)

# Venn plot 
grid.newpage()
draw.triple.venn(area1 = length(chrpos_river1),
                 area2 = length(chrpos_river2),
                 area3 = length(chrpos_river3),
                 n12 = length(chrpos_river12),
                 n13 =  length(chrpos_river13),
                 n23 =  length(chrpos_river23), 
                 n123 = length(chrpos_river123), 
                 category = c("R1", "R3", "R2"), 
                 lty = "blank", show.numbers = TRUE, 
                 fill = c("#C861A5", "springgreen2","#478BCA"))

## Direction of methylation change of river Pudong and river Minhang 
r1_r2_sharedDMC <- subset(myDiff0p.river1, chrpos %in% chrpos_river12)
r2_r1_sharedDMC <- subset(myDiff0p.river2, chrpos %in% chrpos_river12)
colnames(r1_r2_sharedDMC)[colnames(r1_r2_sharedDMC) == "meth.diff"] <- "meth.diff.river1"
colnames(r2_r1_sharedDMC)[colnames(r2_r1_sharedDMC) == "meth.diff"] <- "meth.diff.river2"
r1_r2_sharedDMC <- r1_r2_sharedDMC[, c("chrpos", "meth.diff.river1")]
r2_r1_sharedDMC <- r2_r1_sharedDMC[, c("chrpos", "meth.diff.river2")]
r12_sharedDMC <- merge(r1_r2_sharedDMC, r2_r1_sharedDMC, by = "chrpos", all = TRUE)

r12_sharedDMC$quarant=ifelse(r12_sharedDMC$meth.diff.river1 >0 & r12_sharedDMC$meth.diff.river2 >0, "first",
                      ifelse(r12_sharedDMC$meth.diff.river1 <0 & r12_sharedDMC$meth.diff.river2 >0, "second",
                      ifelse(r12_sharedDMC$meth.diff.river1 <0 & r12_sharedDMC$meth.diff.river2 <0, "third", "fourth")))
nrow(r12_sharedDMC[r12_sharedDMC$quarant=="first",]) #165
nrow(r12_sharedDMC[r12_sharedDMC$quarant=="second",]) #119
nrow(r12_sharedDMC[r12_sharedDMC$quarant=="third",]) #124
nrow(r12_sharedDMC[r12_sharedDMC$quarant=="fourth",]) #104

r12_sharedDMC$direction[which(r12_sharedDMC$meth.diff.river1*r12_sharedDMC$meth.diff.river2 >0)] <- "same"
r12_sharedDMC$direction[which(r12_sharedDMC$meth.diff.river1*r12_sharedDMC$meth.diff.river2 <0)] <- "opposite"

parallel_river12 <- r12_sharedDMC %>% filter(direction == "same")
write.csv(parallel_river12, file = "D:/yzy/WGBS.cov/parallel_river12.csv", row.names = FALSE)

D1 <- ggplot(r12_sharedDMC, aes(x=meth.diff.river1, y=meth.diff.river2, fill=direction)) +
           geom_hline(yintercept=0, col="grey50") +
           geom_vline(xintercept=0, col="grey50") +
           geom_point(colour = "black",shape = 21,size=3, alpha=1)+
           xlab(expression("% methylation difference in river 1")) +
           ylab(expression("% methylation difference in river 2")) +
           scale_fill_manual(values=c("red","pink"))+
           theme_bw() +
           guides(shape = guide_legend(override.aes = list(size = 5, alpha=1), 
                                       fill = guide_legend(override.aes = list(size = 5, alpha=1)))) +
           theme(strip.background = element_blank(), strip.text = element_blank(), legend.position = "none") +
           geom_text(x=45,y=45,label="165",size=4)+
           geom_text(x=-41,y=45,label="119",size=4)+
           geom_text(x=-41,y=-45,label="124",size=4)+
           geom_text(x=45,y=-45,label="104",size=4)

D1

## Direction of methylation change of river Pudong and river Yangpu 
r1_r3_sharedDMC <- subset(myDiff0p.river1, chrpos %in% chrpos_river13)
r3_r1_sharedDMC <- subset(myDiff0p.river3, chrpos %in% chrpos_river13)
colnames(r1_r3_sharedDMC)[colnames(r1_r3_sharedDMC) == "meth.diff"] <- "meth.diff.river1"
colnames(r3_r1_sharedDMC)[colnames(r3_r1_sharedDMC) == "meth.diff"] <- "meth.diff.river3"
r1_r3_sharedDMC <- r1_r3_sharedDMC[, c("chrpos", "meth.diff.river1")]
r3_r1_sharedDMC <- r3_r1_sharedDMC[, c("chrpos", "meth.diff.river3")]
r13_sharedDMC <- merge(r1_r3_sharedDMC, r3_r1_sharedDMC, by = "chrpos", all = TRUE)

r13_sharedDMC$quarant=ifelse(r13_sharedDMC$meth.diff.river1 >0 & r13_sharedDMC$meth.diff.river3 >0, "first",
                      ifelse(r13_sharedDMC$meth.diff.river1 <0 & r13_sharedDMC$meth.diff.river3 >0, "second",
                      ifelse(r13_sharedDMC$meth.diff.river1 <0 & r13_sharedDMC$meth.diff.river3 <0, "third", "fourth")))
nrow(r13_sharedDMC[r13_sharedDMC$quarant=="first",]) #263
nrow(r13_sharedDMC[r13_sharedDMC$quarant=="second",]) #226
nrow(r13_sharedDMC[r13_sharedDMC$quarant=="third",]) #234
nrow(r13_sharedDMC[r13_sharedDMC$quarant=="fourth",]) #302

r13_sharedDMC$direction[which(r13_sharedDMC$meth.diff.river1*r13_sharedDMC$meth.diff.river3 >0)] <- "same"
r13_sharedDMC$direction[which(r13_sharedDMC$meth.diff.river1*r13_sharedDMC$meth.diff.river3 <0)] <- "opposite"

parallel_river13 <- r13_sharedDMC %>% filter(direction == "same")
write.csv(parallel_river13, file = "D:/yzy/WGBS.cov/parallel_river13.csv", row.names = FALSE)

D2 <- ggplot(r13_sharedDMC, aes(x=meth.diff.river1, y=meth.diff.river3, fill=direction)) +
             geom_hline(yintercept=0, col="grey50") +
             geom_vline(xintercept=0, col="grey50") +
             geom_point(colour = "black",shape = 21,size=3, alpha=1)+
             xlab(expression("% methylation difference in river 1")) +
             ylab(expression("% methylation difference in river 3")) +
             scale_fill_manual(values=c("darkgreen","green"))+
             theme_bw() +
             guides(shape = guide_legend(override.aes = list(size = 5, alpha=1), 
                                         fill = guide_legend(override.aes = list(size = 5, alpha=1)))) +
             theme(strip.background = element_blank(), strip.text = element_blank(), legend.position = "none") +
             geom_text(x=48,y=54,label="263",size=4)+
             geom_text(x=-45,y=54,label="226",size=4)+
             geom_text(x=-45,y=-54,label="234",size=4)+
             geom_text(x=48,y=-54,label="302",size=4)

D2

## Direction of methylation change of river Minhang and river Yangpu 
r2_r3_sharedDMC <- subset(myDiff0p.river2, chrpos %in% chrpos_river23)
r3_r2_sharedDMC <- subset(myDiff0p.river3, chrpos %in% chrpos_river23)
colnames(r2_r3_sharedDMC)[colnames(r2_r3_sharedDMC) == "meth.diff"] <- "meth.diff.river2"
colnames(r3_r2_sharedDMC)[colnames(r3_r2_sharedDMC) == "meth.diff"] <- "meth.diff.river3"
r2_r3_sharedDMC <- r2_r3_sharedDMC[, c("chrpos", "meth.diff.river2")]
r3_r2_sharedDMC <- r3_r2_sharedDMC[, c("chrpos", "meth.diff.river3")]
r23_sharedDMC <- merge(r2_r3_sharedDMC, r3_r2_sharedDMC, by = "chrpos", all = TRUE)

r23_sharedDMC$quarant=ifelse(r23_sharedDMC$meth.diff.river2 >0 & r23_sharedDMC$meth.diff.river3 >0, "first",
                      ifelse(r23_sharedDMC$meth.diff.river2 <0 & r23_sharedDMC$meth.diff.river3 >0, "second",
                      ifelse(r23_sharedDMC$meth.diff.river2 <0 & r23_sharedDMC$meth.diff.river3 <0, "third", "fourth")))
nrow(r23_sharedDMC[r23_sharedDMC$quarant=="first",]) #230
nrow(r23_sharedDMC[r23_sharedDMC$quarant=="second",]) #197
nrow(r23_sharedDMC[r23_sharedDMC$quarant=="third",]) #244
nrow(r23_sharedDMC[r23_sharedDMC$quarant=="fourth",]) #331

r23_sharedDMC$direction[which(r23_sharedDMC$meth.diff.river2*r23_sharedDMC$meth.diff.river3 >0)] <- "same"
r23_sharedDMC$direction[which(r23_sharedDMC$meth.diff.river2*r23_sharedDMC$meth.diff.river3 <0)] <- "opposite"

parallel_river23 <- r23_sharedDMC %>% filter(direction == "same")
write.csv(parallel_river23, file = "D:/yzy/WGBS.cov/parallel_river23.csv", row.names = FALSE)

D3 <- ggplot(r23_sharedDMC, aes(x=meth.diff.river2, y=meth.diff.river3, fill=direction)) +
  geom_hline(yintercept=0, col="grey50") +
  geom_vline(xintercept=0, col="grey50") +
  geom_point(colour = "black",shape = 21,size=3, alpha=1)+
  xlab(expression("% methylation difference in river 2")) +
  ylab(expression("% methylation difference in river 3")) +
  scale_fill_manual(values=c("lightblue","blue"))+
  theme_bw() +
  guides(shape = guide_legend(override.aes = list(size = 5, alpha=1), 
                              fill = guide_legend(override.aes = list(size = 5, alpha=1)))) +
  theme(strip.background = element_blank(), strip.text = element_blank(), legend.position = "none") +
  geom_text(x=45,y=60,label="230",size=4)+
  geom_text(x=-50,y=60,label="197",size=4)+
  geom_text(x=-50,y=-60,label="244",size=4)+
  geom_text(x=45,y=-60,label="331",size=4)
            
D3

## Direction of methylation change of river Pudong, river Minhang and river Yangpu 
r1_r2_r3_sharedDMC <- subset(myDiff0p.river1, chrpos %in% chrpos_river123)
r2_r1_r3_sharedDMC <- subset(myDiff0p.river2, chrpos %in% chrpos_river123)
r3_r2_r1_sharedDMC <- subset(myDiff0p.river3, chrpos %in% chrpos_river123)
colnames(r1_r2_r3_sharedDMC)[colnames(r1_r2_r3_sharedDMC) == "meth.diff"] <- "meth.diff.river1"
colnames(r2_r1_r3_sharedDMC)[colnames(r2_r1_r3_sharedDMC) == "meth.diff"] <- "meth.diff.river2"
colnames(r3_r2_r1_sharedDMC)[colnames(r3_r2_r1_sharedDMC) == "meth.diff"] <- "meth.diff.river3"
r1_r2_r3_sharedDMC <- r1_r2_r3_sharedDMC[, c("chrpos", "meth.diff.river1")]
r2_r1_r3_sharedDMC <- r2_r1_r3_sharedDMC[, c("chrpos", "meth.diff.river2")]
r3_r2_r1_sharedDMC <- r3_r2_r1_sharedDMC[, c("chrpos", "meth.diff.river3")]
r123_sharedDMC <- Reduce(function(x, y) merge(x, y, by = "chrpos", all = TRUE), list(r1_r2_r3_sharedDMC, r2_r1_r3_sharedDMC, r3_r2_r1_sharedDMC))

r123_sharedDMC$direction <- ifelse(r123_sharedDMC$meth.diff.river1 * 
                                   r123_sharedDMC$meth.diff.river2 * 
                                   r123_sharedDMC$meth.diff.river3 > 0, "same", "opposite")
nrow(r123_sharedDMC[r123_sharedDMC$direction=="same",]) #77
nrow(r123_sharedDMC[r123_sharedDMC$direction=="opposite",]) #65


