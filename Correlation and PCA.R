#Covariance and the correlation matrix 
head(iris)
#Correlation matrix
cor(iris[,1:4],method="pearson")
cor(iris[iris$Species=="versicolor",1:4],method="pearson") 
cor(iris[iris$Species=="versicolor",1:4],method="spearman") 
#Correlation plot
library(corrplot)
cor_mat=cor(iris[,1:4],method="pearson") # Generate the correlation matrix
corrplot(cor_mat,type = "lower")
#Extract pairs with strong correlations
cor_mat=cor(iris[,1:4],method="pearson")
diag(cor_mat) = NA
cor_mat[upper.tri (cor_mat)] = NA
cor_mat
library(reshape)
cor_melt=melt(cor_mat)
na.omit(cor_melt) # Print reshaped matrix without NA
index=which(cor_melt$value>0.80 | cor_melt$value<(-0.80))
most_cor=cor_melt[index,] # Extract correlations that are greater than 0.8 or less than -0.8
most_cor[order(most_cor$value,decreasing = TRUE),]# Print sorted correlations
#Significant correlations
cor.test(iris$Sepal.Length,iris$Sepal.Width)
library(Hmisc)
rcorr(as.matrix(iris[,1:4]), type="pearson")
rcorr(as.matrix(iris[,1:4]), type="pearson")$P*6
round(rcorr(as.matrix(iris[,1:4]), type="pearson")$P*6,3)
#Covariance matrix
cov(iris[,1:4]) 
var(iris$Sepal.Length)
#Covariance of standardized variables
scale_iris=scale(iris[,1:4])
cov(scale_iris)
cor(iris[,1:4],method="pearson")
#Principal component analysis 

#the sample example 
DBP=c(78,80,81,82,84,86)
SBP=c(126,128,127,130,130,132)
plot(DBP, SBP,xlab="Diastolic BP (mmHg)",ylab="Systolic BP (mmHg)")
BP_mean=(DBP + SBP)/2
BP_sum= DBP + SBP
data.frame(DBP,SBP,BP_mean,BP_sum)
#Principal component analysis manual method
BP=0.8*DBP + 0.6*SBP
data.frame(DBP,SBP,BP)
var(BP)
BP=0.6*DBP + 0.8*SBP
var(BP)
BP=0.98*DBP + 0.2*SBP
var(BP)
BP=0.2*DBP + 0.98*SBP
var(BP)
#PCA involves the computation of the eigenvectors of the covariance matrix
data=cbind(DBP,SBP)
COV=cov(data) # Calculate covariance
eig=eigen(COV) # Compute eigenvectors and eigenvalues
eig
# generate a linear combination with maximal variance. Let’s compute the variance of Y with these weight
alfa1= eig$vectors[1,1] # Extract value in the first row, first column
alfa2= eig$vectors[2,1] # Extract value in the second row, first column
BP=alfa1*DBP + alfa2*SBP
var(BP)
#Calculating the principal components
PC1=eig$vectors[1,1]*(DBP-mean(DBP)) + eig$vectors[2,1]*(SBP-mean(SBP))
round(PC1,1) # Print rounded scores
PC2=eig$vectors[1,2]*(DBP-mean(DBP)) + eig$vectors[2,2]*(SBP-mean(SBP))
round(PC2,1)
plot(PC1,PC2,xlim=c(-6,6),ylim=c(-6,6))
var(PC1)
var(PC2)
#Using the function prcomp
DBP=c(78,80,81,82,84,86)
SBP=c(126,128,127,130,130,132)
data=cbind(DBP, SBP)
pca=prcomp(data)
pca
names(pca)
pca[1]
pca$sdev
pca$sdev^2 # Variance of the PCs (eigenvalues)
round(pca$x,1) # rounded PCs
plot(pca$x,xlim=c(-6,6),ylim=c(-6,6))
#How much “information” is contained in the first PC? 
VT=sum(pca$sdev^2)
VT
pca$sdev[1]^2/VT
#Plot with ggplot2
library(ggplot2)
prop.pca = (pca$sdev^2/sum(pca$sdev^2))*100 # % Variance
dataset = data.frame(pca$x) # Create a data frame of the PCs
ggplot(dataset) +
  geom_point(aes(PC1,PC2), size = 6,col="orange") +
  geom_text(aes(PC1, PC2,label=1:length(PC1)),size=4) +
  labs(x = paste("PC1 (",round(prop.pca[1]) ,"%)", sep=""),
       y = paste("PC2 (",round(prop.pca[2]) , "%)", sep=""))


x1=c(14.2, 7.7, 11.9, 9.2, 13.4, 12.4, 10.9, 9.0, 11.4, 7.2)
x2=c(5.6, 10.4, 9.3, 7.2, 11.4, 5.9, 11.3, 8.0, 6.9, 5.2)
plot(x1,x2,ylim=c(0,20),xlim=c(0,20))
data=cbind(x1,x2)
pca=prcomp(data)
pca$sdev[1]^2/sum(pca$sdev^2) # Compute fraction of variance of PC1
#Standardization and how to extract components 
DBP=c(82.6, 79.1, 81.7, 80.7, 74.9, 79.1, 83.8, 78.4, 82.3, 79.4)
SBP=c(132.1, 129.9, 131.2, 132.1, 125.0, 129.1, 133.1, 127.0, 131.6, 129.2)
Weight=c(71, 79, 78, 66, 70, 64, 60, 67, 64, 77)
Height=c(172, 180, 172, 166, 173, 162, 164, 165, 164, 179)
data=data.frame(DBP,SBP,Weight,Height)
sdata=scale(data)
round(sdata,2) # Print rounded values
(pca=prcomp(sdata))
summary(pca)
pca$sdev^2
round(pca$rotation,2)
round(pca$x,2)
#How many components should we use?
### Take the smallest number of components that explain 80-90% of the data
### Use the Kaiser’s criterion, where we retain components whose variance (eigenvalues) is greater than the average of the eigenvalues.
### Use a scree plot
pca$sdev^2
mean(pca$sdev^2)
plot(pca,type="l")
#Loadings and Varimax rotation 
round(pca$rotation,2)
varmax=varimax(pca$rotation[,1:2])
varmax
print(loadings(varmax),cutoff=0)
#Loadings
sum(pca$rotation[,1]^2)
sum(loadings(varmax)[,1]^2)
pca$sdev[1]^2
library(psych)
pr=principal(data, nfactors = 2, rotate = "none")
pr
sum(pr$loadings[,1]^2)
sum(pr$loadings[,2]^2)
pr=principal(data, nfactors = 2, rotate = "none")
cor(pr$scores[,1],DBP)
pr$values
pr_varmax=principal(data, nfactors = 2, rotate = "varimax")
pr_varmax
cor(pr_varmax$scores[,1],DBP)
round(pr_varmax$scores,2)
