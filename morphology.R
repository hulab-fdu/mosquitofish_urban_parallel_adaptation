install.packages("geomorph")
library(geomorph)
library(ggplot2)
library(car)
library(RRPP)
                          
fishdata <- readland.tps("/Users/yangziyu/Desktop/Urban Parallel Adaptation/morphology/test.tps", specID = "ID")
fishgpa <- gpagen(fishdata)
plot(fishdata)
plot(fishgpa)
Habitat <- factor(c("Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", 
                    "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", 
                    "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", "Rural", 
                    "Urban", "Urban", "Urban", "Urban", "Urban", "Urban", "Urban", "Urban", "Urban", "Urban", 
                    "Urban", "Urban", "Urban", "Urban", "Urban", "Urban", "Urban","Urban", "Urban", 
                    "Urban", "Urban", "Urban", "Urban", "Urban", "Urban", "Urban", "Urban","Urban", "Urban"))
is.factor(Habitat)
Rivers <- factor(c("river1", "river1", "river1", "river1", "river1", "river1", "river1", "river1", "river1", "river1", 
                   "river2", "river2", "river2", "river2", "river2", "river2", "river2", "river2", "river2", "river2", 
                   "river3", "river3", "river3", "river3", "river3", "river3", "river3", "river3", "river3", "river3",  
                   "river1", "river1", "river1", "river1", "river1", "river1", "river1", "river1", "river1", "river1", 
                   "river2", "river2", "river2", "river2", "river2", "river2", "river2", "river2", "river2", 
                   "river3", "river3", "river3", "river3", "river3", "river3", "river3", "river3", "river3", "river3"))
is.factor(Rivers)
Sex <- factor(c("F", "F", "M", "M", "M", "F", "F", "F", "F", "M", 
                "M", "F", "M", "F", "M", "M", "M", "F", "F", "F",
                "M", "F", "M", "F", "F", "F", "M", "F", "M", "F", 
                "F", "M", "F", "M", "M", "F", "F", "F", "M", "F",
                "M", "F", "M", "F", "M", "F", "M", "M", "M", 
                "M", "F", "M", "F", "M", "M", "F", "M", "F", "F"))
is.factor(Sex)

PCA <- gm.prcomp(fishgpa$coords)
pch_shapes <- as.numeric(Rivers)
plot(PCA, col=Habitat, pch=pch_shapes, cex = 1.5)
summary(PCA)
gdf <- geomorph.data.frame(fishgpa, habitat = Habitat, rivers = Rivers, sex = Sex)

## Procrustes ANOVA, note for the order of variate and covariate in the explanatory variables.
fit.common <- procD.lm(coords~habitat+rivers+sex+Csize+habitat*rivers+habitat*Csize+rivers*Csize+sex*Csize
                       +sex*habitat*sex*rivers+sex*habitat*rivers, data = gdf, print.progress = T, iter = 9999, SS.type = "I")
anova(fit.common)
fit_sum <- summary(fit.common)
plotAllometry(fit.common, size = gdf$Csize, logsz = TRUE, method = "PredLine", col = Habitat, pch=pch_shapes)

## MANCOVA with the same formula as ANOVA
full_fit <- manova.update(fit.common, error = rownames(fit_sum$stats.table)[1:7], print.progress = T, tol = 0, verbose = T)
full_sum <- summary(full_fit)
full_sum

## Run a PCA on the sums of squares and cross products matrix for the 'habitat' term
sscp=as.matrix(as.data.frame(full_fit$MANOVA$SSCP$obs$habitat$SS))
sscp.pca <- prcomp(sscp, center = T, scale. = F) # scale. = F uses a covariance matrix
print(sscp.pca) 
plot(sscp.pca, type = "l")
summary(sscp.pca) # Should have almost all the variance explained on the first PC axis

## eigenvector, i.e., divergence vector is the PC1 that summarizes the linear comnination of variables
divergence.vector <- sscp.pca$rotation[,1]
## Multiply the coord by the divergence vector (1st PC) to produce divergence vector score
dvs <- as.matrix(two.d.array(gdf$coords)) %*% divergence.vector
two.d.array=data.frame(two.d.array(gdf$coords))
two.d.array$DVS <- dvs
two.d.array$habitat=Habitat
two.d.array$rivers=Rivers

last29 <- two.d.array[(nrow(two.d.array)-28):nrow(two.d.array), ]
first30 <- two.d.array[1:30, ]
two.d.array <- rbind(last29, first30)
# two.d.array$habitat=Habitat

ggplot(two.d.array, aes(x = Habitat, y = DVS, fill = Habitat)) + 
  geom_boxplot(color = "black", width = .5) + 
  theme_classic() + 
  theme(axis.title.y = element_blank()) + 
  scale_fill_manual(values = c("white", "white")) + 
  ylab("DVS") + 
  theme(axis.text.x = element_text(hjust = 0.5)) + 
  theme(plot.title = element_text(size = 20, hjust = 0.5)) +
  theme(text = element_text(size = 14)) + 
  theme(axis.line.x = element_line(color="black", size = 0.5)) + 
  theme(axis.text.y = element_text(hjust = 1, face = "italic")) + 
  theme(axis.title.x = element_text(vjust = -2)) + 
  theme(legend.position = "bottom") + 
  theme(plot.margin = margin(t = 1, r = 5, b = 1, l = 1, unit = "cm"))

## test the difference between groups. BE CAREFUL if your data are paired or not!!!
diff_morph <- wilcox.test(two.d.array$DVS[1:30], two.d.array$DVS[31:59], paired=FALSE)
print(diff_morph)
#data:  two.d.array$DVS[1:30] and two.d.array$DVS[31:59]
#W = 234, p-value = 0.001978

## Visualize fish shape along PCA
meanshape <- mshape(fishgpa$coords, na.action = 1)
ShapePC <- gm.prcomp(fishgpa$coords)
summary(ShapePC)
habitat_colors <- c("Urban" = "green", "Rural" = "red")
plot(ShapePC, pch = 21, cex = 1.5, col = habitat_colors)
#picknplot.shape(plot(ShapePC, pch=21, cex=1.5))
PC.Scores <- as.data.frame(ShapePC$x)
PC1 <- PC.Scores$Comp1
predictor <- shape.predictor(fishgpa$coords, x = PC1, Intercept = FALSE, method = c("LS"), pred1 = min(PC1), pred2 = max(PC1))
Links <- read.csv("D:/yzy/fish_morphology/Links.csv", header = 1)
plotRefToTarget(meanshape, predictor$pred1, links = Links)
plotRefToTarget(meanshape, predictor$pred2, links = Links)

#PC2 <- PC.Scores$Comp2
#predictor <- shape.predictor(fishgpa$coords, x = PC2, Intercept = FALSE, method = c("LS"), pred1 = min(PC2), pred2 = max(PC2))
#plotRefToTarget(meanshape, predictor$pred1)
#plotRefToTarget(meanshape, predictor$pred2)

## Plot the dvs for different rivers and test if it is significant
## River Pudong
two.d.array_river1 <- two.d.array[two.d.array$river == "river1", ]
two.d.array_river1$habitat <- factor(two.d.array_river1$habitat, levels = c("Urban", "Rural"))
ggplot(two.d.array_river1, aes(x = habitat, y = DVS, fill = habitat)) + 
  geom_boxplot(color = "black", width = .5) + 
  theme_classic() + 
  theme(axis.title.y = element_blank()) + 
  scale_fill_manual(values = c("#9805c6", "#fc5fef")) + 
  ylab("DVS") + 
  theme(axis.text.x = element_text(hjust = 0.5)) + 
  theme(plot.title = element_text(size = 20, hjust = 0.5)) +
  theme(text = element_text(size = 14)) + 
  theme(axis.line.x = element_line(color="black", size = 0.5)) + 
  theme(axis.text.y = element_text(hjust = 1, face = "italic")) + 
  theme(axis.title.x = element_text(vjust = -2)) + 
  theme(legend.position = "bottom") + 
  theme(plot.margin = margin(t = 1, r = 5, b = 1, l = 1, unit = "cm"))
diff_morph1 <- wilcox.test(two.d.array_river1$DVS[1:10], two.d.array_river1$DVS[11:20], paired=F)
print(diff_morph1)
#data:  two.d.array_river1$DVS[1:10] and two.d.array_river1$DVS[11:20]
#W = 12, p-value = 0.002879

## River Minhang
two.d.array_river2 <- two.d.array[two.d.array$river == "river2", ]
two.d.array_river2$habitat <- factor(two.d.array_river2$habitat, levels = c("Urban", "Rural"))
ggplot(two.d.array_river2, aes(x = habitat, y = DVS, fill = habitat)) + 
  geom_boxplot(color = "black", width = .5) + 
  theme_classic() + 
  theme(axis.title.y = element_blank()) + 
  scale_fill_manual(values = c("red", "#feb9ca")) + 
  ylab("DVS") + 
  theme(axis.text.x = element_text(hjust = 0.5)) + 
  theme(plot.title = element_text(size = 20, hjust = 0.5)) +
  theme(text = element_text(size = 14)) + 
  theme(axis.line.x = element_line(color="black", size = 0.5)) + 
  theme(axis.text.y = element_text(hjust = 1, face = "italic")) + 
  theme(axis.title.x = element_text(vjust = -2)) + 
  theme(legend.position = "bottom") + 
  theme(plot.margin = margin(t = 1, r = 5, b = 1, l = 1, unit = "cm"))
diff_morph2 <- wilcox.test(two.d.array_river2$DVS[1:9], two.d.array_river2$DVS[10:19], paired=F)
print(diff_morph2)
#data:  two.d.array_river2$DVS[1:9] and two.d.array_river2$DVS[10:19]
#W = 22, p-value = 0.06525

## River Yangpu
two.d.array_river3 <- two.d.array[two.d.array$river == "river3", ]
two.d.array_river3$habitat <- factor(two.d.array_river3$habitat, levels = c("Urban", "Rural"))
ggplot(two.d.array_river3, aes(x = habitat, y = DVS, fill = habitat)) + 
  geom_boxplot(color = "black", width = .5) + 
  theme_classic() + 
  theme(axis.title.y = element_blank()) + 
  scale_fill_manual(values = c("#f46810", "#fbbf32")) + 
  ylab("DVS") + 
  theme(axis.text.x = element_text(hjust = 0.5)) + 
  theme(plot.title = element_text(size = 20, hjust = 0.5)) +
  theme(text = element_text(size = 14)) + 
  theme(axis.line.x = element_line(color="black", size = 0.5)) + 
  theme(axis.text.y = element_text(hjust = 1, face = "italic")) + 
  theme(axis.title.x = element_text(vjust = -2)) + 
  theme(legend.position = "bottom") + 
  theme(plot.margin = margin(t = 1, r = 5, b = 1, l = 1, unit = "cm"))
diff_morph3 <- wilcox.test(two.d.array_river1$DVS[1:10], two.d.array_river1$DVS[11:20], paired=F)
print(diff_morph3)
#data:  two.d.array_river1$DVS[1:10] and two.d.array_river1$DVS[11:20]
#W = 12, p-value = 0.002879

## Visualize fish shape along PCA in different rivers
## River Pudong 
river1coords <- fishgpa$coords[, , c(1:10, 31:40)]
meanshape1 <- mshape(river1coords, na.action = 1)
ShapePCriver1 <- gm.prcomp(river1coords)
summary(ShapePCriver1)
plot(ShapePCriver1, pch = 21, cex = 1.5, col = habitat_colors)
PC.Scores.river1 <- as.data.frame(ShapePCriver1$x)
PC1.river1 <- PC.Scores.river1$Comp1
predictor <- shape.predictor(river1coords, x = PC1.river1, Intercept = FALSE, method = c("LS"), pred1_river1 = min(PC1.river1), pred2_river1 = max(PC1.river1))
plotRefToTarget(meanshape1, predictor$pred1_river1, links = Links)
plotRefToTarget(meanshape1, predictor$pred2_river1, links = Links)

## River Minhang
river2coords <- fishgpa$coords[, , c(11:20, 41:50)]
meanshape2 <- mshape(river2coords, na.action = 1)
ShapePCriver2 <- gm.prcomp(river2coords)
summary(ShapePCriver2)
plot(ShapePCriver2, pch = 21, cex = 1.5, col = habitat_colors)
PC.Scores.river2 <- as.data.frame(ShapePCriver2$x)
PC1.river2 <- PC.Scores.river2$Comp1
predictor <- shape.predictor(river2coords, x = PC1.river2, Intercept = FALSE, method = c("LS"), pred1_river2 = min(PC1.river2), pred2_river2 = max(PC1.river2))
plotRefToTarget(meanshape2, predictor$pred1_river2, links = Links)
plotRefToTarget(meanshape2, predictor$pred2_river2, links = Links)

## River Yangpu
river3coords <- fishgpa$coords[, , c(21:30, 51:60)]
meanshape3 <- mshape(river3coords, na.action = 1)
ShapePCriver3 <- gm.prcomp(river3coords)
summary(ShapePCriver3)
plot(ShapePCriver3, pch = 21, cex = 1.5, col = habitat_colors)
PC.Scores.river3 <- as.data.frame(ShapePCriver3$x)
PC1.river3 <- PC.Scores.river3$Comp1
predictor <- shape.predictor(river3coords, x = PC1.river3, Intercept = FALSE, method = c("LS"), pred1_river3 = min(PC1.river3), pred2_river3 = max(PC1.river3))
plotRefToTarget(meanshape3, predictor$pred1_river3, links = Links)
plotRefToTarget(meanshape3, predictor$pred2_river3, links = Links)

