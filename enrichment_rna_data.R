#Part 1: Prepare dataset
data<-read.csv("./dge_data.csv", header=TRUE)
head(data)
setwd("C:/Users/ramka/Downloads")
getwd()
nrow(data)
dim(data)
str(data)
nrow(data[duplicated(data$Gene.Symbol),])
#Remove duplicated genes. How many genes are kept?
data<-data[!duplicated(data$Gene.Symbol),]
nrow(data)
#Part 2: Gene Set Analysis
if (!require("org.Hs.eg.db"))BiocManager::install("org.Hs.eg.db")
if (!require("ReactomePA"))BiocManager::install("ReactomePA")
if (!require("ggplot2"))BiocManager::install("ggplot2")
#Load packages
library(org.Hs.eg.db)
library(ReactomePA)
library(ggplot2)
#1. Over-Representation Analysis (ORA)
#Create a new object (sig) with the symbol of the genes that have a padj < 0.05
sig<-data$Gene.Symbol[which(data$padj < 0.05)]
head(sig)
data_ora<-mapIds(org.Hs.eg.db,
                 keys= sig,
                 column="ENTREZID",
                 keytype="SYMBOL")
head(data_ora)
NAs<-data_ora[is.na(data_ora)]
length(NAs)
paste0("Number of genes before filtering NA values = ", length(data_ora))
data_ora<-data_ora[!is.na(data_ora)]
paste0("Number of genes after filtering NA values = ", length(data_ora))
# NA values
duplicated<-data_ora[duplicated(data_ora)]
length(duplicated)
# Remove NA values
paste0("Number of genes before filtering duplicated values = ", length(data_ora))
data_ora<-data_ora[!duplicated(data_ora)]
paste0("Number of genes after filtering duplicated values = ", length(data_ora))
ora<-enrichPathway(gene=data_ora,pvalueCutoff=0.05, readable=T)
knitr::kable(ora@result[1:10,c(2,3,6)],digits=20)
nrow(ora)
nrow(ora@result[which(ora@result$p.adjust<0.05),])
dotplot(ora,font.size=7) +
  ggtitle("Dotplot ORA with sig genes padj < 0.05")
# Extract genes with padj < 0.01
sig2<-data$Gene.Symbol[which(data$padj < 0.01)]
# Convert Gene Symbols into Gene Entrez ID
sig2_GeneEntrez<-mapIds(org.Hs.eg.db,
                        keys=sig2,
                        column="ENTREZID",
                        keytype="SYMBOL")
# Perform ORA
ora2<-enrichPathway(gene=sig2_GeneEntrez,pvalueCutoff=0.05, readable=T)
# Visualize ORA results
dotplot(ora2,font.size=7) +
  ggtitle("Dotplot ORA with sig genes padj < 0.01")
#Gene Set Enrichment Analysis (GSEA)
data_gsea <- data$Log2FoldChange
names(data_gsea) <- data$Gene.Symbol
length(data_gsea)
head(data_gsea)
names(data_gsea)<-mapIds(org.Hs.eg.db,
                         keys=names(data_gsea),
                         column="ENTREZID",
                         keytype="SYMBOL")
head(data_gsea)
NAs<-data_gsea[is.na(names(data_gsea))]
     length(NAs)
    paste0("Number of genes before filtering NA values = ", length(data_gsea))
print(paste0("Number of genes after filtering NA values = ", length(data_gsea)-length(NAs)))
data_gsea<-data_gsea[!is.na(names(data_gsea))]
paste0("Number of genes after filtering NA values = ", length(data_gsea))
# Duplicated values
duplicated<-data_gsea[duplicated(names(data_gsea))]
length(duplicated)
# Remove Duplicated values
paste0("Number of genes before filtering duplicated values = ", length(data_gsea))
data_gsea<-data_gsea[!duplicated(names(data_gsea))]
paste0("Number of genes after filtering duplicated values = ", length(data_gsea))
head(data_gsea) # Before sorting based on decreasing Log2 Fold Change value
data_gsea<-sort(data_gsea,decreasing = TRUE)
head(data_gsea) # top 6 genes with highest FoldChange
tail(data_gsea) # top 6 genes with lowest FoldChange
##Run a gene set enrichment analysis with the gsePathway function.
set.seed(123)
gsea <- gsePathway(data_gsea,
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "BH",
                   verbose = FALSE,
                   eps=0,
                   seed=TRUE)
nrow(gsea)
# or
nrow(gsea@result[which(gsea@result$p.adjust < 0.05),])
dotplot(gsea,font.size=7)
dotplot(gsea, x="NES", font.size=7)
#Identify the pathway with the highest absolute NES
# Sort the gsea data frame based on absolute decreasing NES values
gsea@result$NES<-sort(abs(gsea@result$NES),decreasing = TRUE)
head(gsea@result[,c("Description","NES")],10)
#Use the ViewPathway() function to visualize the fold change of the genes included in the pathway with the
#fifth highest NES 
fifth_highest_abs_NES_pathway<-gsea@result[5,"Description"]
fifth_highest_abs_NES_pathway # [1] "Translation"
## [1] "L13a-mediated translational silencing of Ceruloplasmin expression"
viewPathway(fifth_highest_abs_NES_pathway, readable = TRUE, foldChange = data_gsea)+
  ggtitle(paste0(fifth_highest_abs_NES_pathway, " Pathway"))
#Use emapplot() function to visualize connections (overlapping gene sets)
# Sort based on p-adjusted values for highest enriched pathways
gsea@result$p.adjust<-sort(gsea@result$p.adjust, decreasing = FALSE)
head(gsea@result[,c(2,3,5,7)])
##enrichplot
library(enrichplot)
pwt<-pairwise_termsim(gsea)
emapplot(pwt,showCategory = 6)+ # Overlapping gene sets will have thicker edges
  ggtitle("Enrichment map")+
  theme(plot.title = element_text(color="black", size=14, face="bold.italic"))

