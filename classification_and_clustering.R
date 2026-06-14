#clustering anlysis & classification models
#clustering anlysis 
library(BioStudies)
library(knitr)
files <- getBio(accession = "E-MTAB-5287", path = "data")
kable(files, caption = "Downloaded processed files")
countTable <- read.table("data/E_MTAB_5287_RawReadsMatrix_humanTHP1.txt",
                         header = TRUE, as.is = TRUE, row.names = 1, sep = "\t")
dim(countTable) # 60448 genes and 12 samples
kable(colnames(countTable),caption="Names of columns in count Table")
# Define timepoints
timepoints<-factor(rep(c("0h","4h","24h","48h"),each=3),levels=c("0h","4h","24h","48h"))
timepoints
#Filter low counts
library(edgeR)
meanLog2CPM <- rowMeans(log2(cpm(countTable) + 1))
hist(meanLog2CPM)
# Number of genes with meanLog2CPM <= 1
sum(meanLog2CPM<=1)
# dim() to check the new number of rows (genes) and columns (samples) before filtering out
# genes with meanLog2CPM <= 1
dim(countTable) # 60448 genes and 12 samples
# Extract genes with meanLog2CPM > 1 (remove genes with meanLog2CPM <= 1)
countTable <- countTable[meanLog2CPM > 1, ]
# dim() to check the new number of rows (genes) and columns (samples) after filtering out
# genes with meanLog2CPM <= 1
dim(countTable) # 14305 genes and 12 samples
library(DESeq2)
# Create DESeq object for normalization using DESeq2 package
dds <- DESeqDataSetFromMatrix(countData = countTable,
                              design = ~ timepoints,
                              colData = data.frame(timepoints))
# Normalize using rlog() function implemented in DESeq2 package
# For datasets with small sample size (<30) rlog method is recommended over vst
normCounts <- rlog(dds, blind = FALSE)
# Visualize distribution of normalized counts by plotting a histogram
hist(assay(normCounts), main = "E-MTAB-5287")
# The rowSds() and the rowMeans() functions will calculate
# standard deviation and the mean of each gene in the normalized counts respectively
cofVar <- rowSds(assay(normCounts)) / rowMeans(assay(normCounts))
# Plot coefficient of Variation of each gene and its correspoding mean for appropiate
# selection of threshold
plot(x=rowMeans(assay(normCounts)), y=cofVar)
abline(h=0.1, col="red")
# We will filter out genes with Coefficient of variation < 0.1
normCounts <- normCounts[cofVar > 0.1, ]
# dim() to check the new number of rows (genes) and columns (samples)
# after filtering out genes with Coefficient of variation < 0.1
dim(normCounts) # 672 genes 12 samples

# Clustering analysis

#calculate distance matrix of samples using Euclidean distance (transposed for clustering samples)
d <- dist(t(assay(normCounts)), method = "euclidean")
par(mfrow=c(1,3))
# Hierarchical cluster analysis using single linkage agglomeration method
hc <- hclust(d, method="single")
plot(hc,main="Euclidean with single linkage")
# Hierarchical cluster analysis using complete linkage agglomeration method
hc <- hclust(d, method="complete")
plot(hc,main="Euclidean with complete linkage")
# Hierarchical cluster analysis using average linkage agglomeration method
hc <- hclust(d, method="average")
plot(hc,main="Euclidean with average linkage")

#calculate correlation of samples using Pearson correlation
corr <- cor(assay(normCounts), method = "pearson")
corr <- as.dist(1-corr)
par(mfrow=c(1,3))
# Hierarchical cluster analysis using single linkage agglomeration method
hc <- hclust(corr, method="single")
plot(hc,main="Pearson with single linkage")
# Hierarchical cluster analysis using complete linkage agglomeration method
hc <- hclust(corr, method="complete")
plot(hc,main="Pearson with complete linkage")
# Hierarchical cluster analysis using average linkage agglomeration method
hc <- hclust(corr, method="average")
plot(hc,main="Pearson with average linkage")
# Clustering of samples based on Pearson correlation with average linkage
corr <- cor(assay(normCounts), method = "pearson")
corr <- as.dist(1-corr)
hc <- hclust(corr, method="average")
# cut tree by number of clusters
k<-3 # number of clusters
clusters <- cutree(hc, k=k)
print(head(clusters))
# cut tree by height
h<-0.05 # height
clusters <- cutree(hc, h=h)
print(head(clusters))
# Visualization of dendrograms
par(mfrow=c(1,2))
# Plot dendrogram
plot(hc,main=paste0("cut tree ",k," clusters"))
# Draw rectangle in dendrogram based on number of clusters k
rect.hclust(hc , k=k, border="red")
# Plot dendrogram
plot(hc,main=paste0("cut tree height ",h))
# Draw rectangle in dendrogram based on height h
rect.hclust(hc , h=h, border="red")
# Number of genes
nrow(assay(normCounts))
# Clustering of genes based on Pearson correlation with average linkage
corr <- cor(t(assay(normCounts)), method = "pearson") # For gene clustering it is required to transpose
corr <- as.dist(1-corr)
hc <- hclust(corr, method="average")
# cut tree by k clusters
k<-10 # number of clusters
clusters <- cutree(hc, k=k)
# Calculate number of genes present in each cluster using table()
print(table(clusters))
# Plot dendrogram
plot(hc,main=paste0("cut tree ",k," clusters"),cex=0.5)
# Draw rectangle in dendrogram based on number of clusters k
rect.hclust(hc , k=k, border="red") 
# Calculate number of genes for each cluster using table()
print(table(clusters))
# Genes in cluster 3
cluster<-3
print(head(clusters[which(clusters==cluster)]))
# Extract genes that belong to cluster 3
cl<-assay(normCounts)[which(clusters==cluster),]
# Visualize rows 1-6 and columns 1-6 of cluster
dim(cl)[1:6, 1:6]

# Visualize gene expression profile in samples for genes in cluster X
par(mar=c(9,4,4,4))
matplot(t(cl), type = "l", xaxt = "n",main=paste0("Expression profile genes \n Cluster ",cluster))
axis(1, at = 1:12, labels = colnames(normCounts), las = 2) # to add samples names to the x axis
# Genes in cluster 7
cluster<-7
print(head(clusters[which(clusters==cluster)]))
# Extract genes that belong to cluster
cl<-assay(normCounts)[which(clusters==cluster),]
# Visualize rows 1-6 and columns 1-6 of cluster
cl[1:6,1:6]
# Visualize gene expression profile in samples for genes in cluster X
par(mar=c(9,4,4,4))
matplot(t(cl), type = "l", xaxt = "n",main=paste0("Expression profile genes \n Cluster ",cluster))
axis(1, at = 1:12, labels = colnames(normCounts), las = 2) # to add samples names to the x axis


#k means cluster
# Define number of clusters
k<- 10
# set random seed
set.seed(123)
# Perform k-means clustering with k clusters
km <- kmeans(assay(normCounts), k, iter.max = 1000)
# Calculate number of genes for each cluster using table()
print(table(km$cluster)) # alternatively km$size
# Visualize expression profile of genes in cluster 4
cluster<-4
cl<-assay(normCounts)[which(km$cluster==cluster),]
dim(cl)
cl[1:6,1:6]
# Modify margins using par(mar) for better visualization
par(mar=c(9,4,4,4))
# Plot gene expression profiles for each samples for genes in cluster 4
matplot(t(cl), type = "l", xaxt = "n",main=paste0("Expression profile genes \n Cluster ",cluster))
axis(1, at = 1:12, labels = colnames(normCounts), las = 2) # to add samples names to the x axis
km$withinss # Vector of within-cluster sum of squares, one component per cluster.
km$betweenss # The between-cluster sum of squares, i.e. totss-tot.withinss.
#Write one of the clusters to an Excel file on disk.

library(openxlsx)
# Cluster 10
cluster<-10
cl<-assay(normCounts)[which(km$cluster==cluster),]
write.xlsx(data.frame(rownames(cl), cl), file = paste0("cl",cluster,".xlsx")

           
#Classification analysis models- decission tree and random forest            
library(BioStudies)
library(SummarizedExperiment)
#Downloading data
files <- getBio(accession = "E-MTAB-9484", path = "data")
#Reading in the counts
countTable <- read.table(file = "data/20190328_LR_R08_raw_counts.tsv",
                         header = TRUE,
                         as.is = TRUE,
                         sep = "\t",
                         row.names = 1)
#Define study design
sdrf <- read.table("data/E-MTAB-9484.sdrf.txt",
                   header = TRUE,
                   as.is = TRUE,
                   sep = "\t")
sdrf <- sdrf[match(colnames(countTable), sdrf$Assay.Name), ]
knockout <- factor(make.names(sdrf$Factor.Value.RNA.interference.))
treatment <- factor(sdrf$Factor.Value.compound.)

#Filter low counts
library(edgeR)
meanLog2CPM <- rowMeans(log2(cpm(countTable) + 1))
hist(meanLog2CPM)
dim(countTable)
countTable <- countTable[meanLog2CPM > 1, ]
dim(countTable)
#Normalizing counts
library(DESeq2)
dds <- DESeqDataSetFromMatrix(
  countData = countTable,
  design = ~ Knockout + Treatment,
  colData = data.frame(
    Knockout = knockout,
    Treatment = treatment))
normCounts <- rlog(dds, blind = FALSE)
library(caret)
#New score function
rfSBF$score <- function(x, y){
  sd(x) / mean(x)
}
#New filter function
rfSBF$filter <- function(score, x, y){
  topCoV <- score > quantile(score, 0.9)
  names(score) %in% names(score)[topCoV]
}

#Decision tree fit function
dtSBF <- rfSBF
dtSBF$fit <- function(x, y, ...){
  loadNamespace("C50")
  C50::C5.0(x = x, y = y)
}
trainingSet <- data.frame(t(assay(normCounts)))

#Decision tree (C5.0)
dtControl <- sbfControl(functions = dtSBF,
                        method = "loocv",
                        saveDetails = TRUE,
                        verbose = FALSE)
dtModel <- sbf(trainingSet, treatment,
               sbfControl = dtControl)
#Show model
summary(dtModel$fit)
#Print confusion matrix from validation
confusionMatrix(dtModel$pred$predictions$pred, treatment)
#Set random seed
set.seed(123)
#Random forest
rfControl <- sbfControl(functions = rfSBF,
                        method = "loocv",
                        saveDetails = TRUE,
                        verbose = FALSE)
rfModel <- sbf(trainingSet, treatment,
               sbfControl = rfControl)
#Show model
rfModel$fit
#Print confusion matrix from validation
confusionMatrix(rfModel$pred$predictions$pred, treatment)

