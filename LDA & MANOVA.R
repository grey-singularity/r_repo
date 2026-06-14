#Linear discriminant analysis 
Temp=c(36.0, 37.2, 36.5, 39.4, 39.6, 40.7,37.6, 42.2, 38.5, 39.4, 38.6, 42.7)
CRP=c(40.0, 11.1, 30.0, 21.4, 10.7, 3.4,42.0, 31.1, 50.0, 60.4, 45.7, 17.3)
Group=factor(c(rep("Virus",6),rep("Bacteria",6)),levels=c("Virus","Bacteria"))
df=data.frame(CRP,Temp,Group)
par(mfrow=c(1,2))
stripchart(CRP~Group,data=df,ylim=c(0,80),ylab="CRP (mg/L)",vertical = TRUE,xlim=c(0.5,2.5))
stripchart(Temp~Group,data=df,ylim=c(35,43),ylab="Temp (C)",vertical = TRUE,xlim=c(0.5,2.5))
plot(df$Temp,df$CRP,col=df$Group)
legend("topright", legend=levels(df$Group),pch=1, col=1:2)
# Split data into groups
Virus_data=subset(df[,1:2], Group=="Virus")
Bacteria_data=subset(df[,1:2], Group=="Bacteria")
n1=nrow(Virus_data);n2=nrow(Bacteria_data)
W=((n1-1)*cov(Virus_data)+(n2-1)*cov(Bacteria_data))/(n1+n2-2)
W 
T=cov(df[,1:2])
T
B=T-W
B
S= solve(W)%*%B
eig=eigen(S)
eig
alfa1=eig$vectors[1,1]
alfa2=eig$vectors[2,1]
D=alfa1*CRP+alfa2*Temp
Vars=tapply(D,Group,var)
pooled_var=((n1-1)*Vars[1]+(n2-1)*Vars[2])/(n1+n2-2)
#we divide the weights by the pooled standard deviation:
eig$vectors[,1]/sqrt(pooled_var)
#Using the lda function
library(MASS)
fit = lda(Group ~ CRP + Temp, data=df)
fit
alfa1=fit$scaling[1] # Discriminant loading for CRP
alfa2=fit$scaling[2] # Discriminant loading for Temp
D=alfa1*CRP+alfa2*Temp # Scores
D
#calculate the centered discriminant scores by:
D=alfa1*(CRP-mean(CRP))+alfa2*(Temp-mean(Temp)) # same as D-mean(D)
#discriminant scores can easily be extracted from the output of the “lda” function by using the “predict” function:
D1=predict(fit)$x # Discriminant scores
D1
stripchart(D1~Group,ylim=c(-4,4),vertical = TRUE,xlim=c(0.5,2.5))
abline(h=0,col="red")
#Distances in space 
x=c(2,3)
10
y=c(2,4)
data1=data.frame(x,y)
dist(data1, method = "euclidean")
#calculate the Euclidean distances between seven individuals based on their height and weight. 

Weight=c(80,58,65,70,90,100,50)
Height=c(190,171,175,169,182,183,165)
df=data.frame(Weight,Height)
plot(Weight,Height,ylim=c(160,max(Height)+5))
text(Weight,Height+2,1:7,col="red")
#that persons 2, 3 and 4 seem to be close. Person 1 seems to have the longest distance to its closest neighbor
dist_mat=dist(df, method = "euclidean")
round(dist_mat,1)
#Centroid
x=c(2,2,3,5)
y=c(2,4,2,4)
df=data.frame(x,y)
colMeans(df)
#Mahalanobis distance
rm(list=ls())
x=c(4.6, 4.4, 3.9, 3.9, 3.8, 3.5, 3.8, 3.4, 3.0, 2.7, 3.7, 3.0, 2.5, 2.2, 2.9, 2.5, 2.3, 2.1, 2.1, 1.5)
y=c(4.6, 4.1, 4.5, 3.9, 3.5, 4.0, 3.3, 3.2, 3.7, 3.5, 2.1, 2.7, 3.1, 3.2, 2.3, 2.0, 2.3, 1.8, 1.4, 1)
df=data.frame(x,y)
centroid=c(mean(x),mean(y))
v1=c(5,5) # Data point 1
v2=c(5,1) # Data point 2
dist(rbind(v1,centroid), method = "euclidean")
dist(rbind(v2,centroid), method = "euclidean")
#where x and y are our coordinates of the data point of interest
W=cov(df) # Covariance matrix
S1=solve(W) # Inverse of the covariance matrix
# Mahalanobis distance between data point 1 and the centroid
sqrt(t(v1-centroid)%*%S1%*%(v1-centroid))
sqrt(t(v2-centroid)%*%S1%*%(v2-centroid))
#R’s function “mahalanobis” to compute the same thing
MD2=mahalanobis(v1,centroid, W) # Squared Mahalanobis distance
sqrt(MD2)
MD2=mahalanobis(v2,centroid, W) # Squared Mahalanobis distance
sqrt(MD2)
#The error ellipse
plot(x,y,xlim=c(0,6),ylim=c(0,6))
library(ellipse)
alfa=0.05 # To get a 95% error ellipse
lines(ellipse(cor(df),scale=c(sd(x),sd(y)),centre=centroid,level=1-alfa),col="red",lwd=4)
#the squared Mahalanobis distance to compute p-values based on a Chi-square
MH2=mahalanobis(df, centroid, cov(df))
p_val=1-pchisq(MH2,df=2)
data3=data.frame(df,MH2,p_val)
head(data3[order(data3$MH2,decreasing = TRUE),]) # Print the first 6 rows of the sorted data frame
#Hotelling's T-square and MANOVA 
Temp=c(36.0, 37.2, 36.5, 39.4, 39.6, 40.7,37.6, 42.2, 38.5, 39.4, 38.6, 42.7)
CRP=c(40.0, 11.1, 30.0, 21.4, 10.7, 3.4,42.0, 31.1, 50.0, 60.4, 45.7, 17.3)
Group=factor(c(rep("Virus",6),rep("Bacteria",6)),levels=c("Virus","Bacteria"))
df=data.frame(CRP,Temp,Group)
fit = manova(cbind(CRP,Temp) ~ Group,data=df)
summary(fit)
#Assumptions for MANOVA
#MANOVA relies on the following assumptions:
# 1. multivariate normality,
# 2. no outliers,
# 3. homogeneity of variance-covariance matrices,
# 4. no multicollinearity,
# 5. linear relationship of the dependent variables.

#Multivariate normality

# We first split the groups
V=subset(df,Group=="Virus")
B=subset(df,Group=="Bacteria")
library(mvnormtest)
mshapiro.test(t(V[,1:2])) # Check multivariate normality of the viral data

mshapiro.test(t(B[,1:2])) # Check multivariate normality of the bacterial data

#Outliers
MD_V=mahalanobis(V[,1:2], colMeans(V[,1:2]), cov(V[,1:2]))
MD_B=mahalanobis(B[,1:2], colMeans(B[,1:2]), cov(B[,1:2]))
1-pchisq(MD_V,df=2)
1-pchisq(MD_B,df=2)
#Homogeneity of variance-covariance matrices
library(biotools)
boxM(df[,1:2], df[,3])
#No multicollinearity
cor(Temp,CRP)
#Linear relationship of the dependent variables
plot(Temp,CRP)
#Calculate the Hotelling's T-square by hand (optional)
Group1=subset(df[,1:2], Group=="Virus") # Extract data for the virus group
Group2=subset(df[,1:2], Group=="Bacteria") # Extract data for the bacteria group
Centroid_G1=apply(Group1,2,mean) # Calculate the mean of each column (variable)
Centroid_G2=apply(Group2,2,mean) # Calculate the mean of each column (variable)
#the pooled within-group covariance matrix by
n1=nrow(Group1);n2=nrow(Group2)
W = ((n1-1)*cov(Group1)+(n2-1)*cov(Group2))/(n1+n2-2) # Pooled covariance matrix (n1=n2)
#calculate the squared Mahalanobis distance and the T2 score by:
MD2=mahalanobis(Centroid_G1, Centroid_G2, W)
T2=((n1*n2)/(n1+n2))*MD2
#compute the F-ratio and the p-value by:
p=2 # Number of dependent variables
F=((n1+n2-p-1)/(p*(n1+n2-2)))*T2
1-pf(F,p , (n1+n2-p-1)) # Compute p-value from f-distribution

#The Hotelling's T-square can also be calculated by the “HotellingsT2” function in the “ICSNP” package
library(ICSNP)
HotellingsT2(cbind(Temp, CRP) ~ Group)
#Calculate the MANOVA by hand (optional)
cCRP=CRP-mean(CRP)
cTemp=Temp-mean(Temp)
mat=cbind(cCRP,cTemp)
sscpT=t(mat)%*%mat
sscpT

# calculate the within-groups sums of squares and cross-product matrix b
cCRP_V=CRP[Group=="Virus"]-mean(CRP[Group=="Virus"])
cTemp_V=Temp[Group=="Virus"]-mean(Temp[Group=="Virus"])
cCRP_B=CRP[Group=="Bacteria"]-mean(CRP[Group=="Bacteria"])
cTemp_B=Temp[Group=="Bacteria"]-mean(Temp[Group=="Bacteria"])
matV=cbind(cCRP_V,cTemp_V)
matB=cbind(cCRP_B,cTemp_B)
sscpW1=t(matV)%*%matV
sscpW2=t(matB)%*%matB
sscpW=sscpW1+sscpW2
sscpW

sscpB=sscpT-sscpW
sscpB
S=solve(sscpW)%*%sscpB
eigen(S)
#now calculate different test statistics of the MANOVA, for example, Wilk’s lambda by:
prod(1/(1+eigen(S)$values))
#the exact same test statistic as generated by the “manova” function if we run Wilk’s lambda:
fit = manova(cbind(CRP,Temp) ~ Group,data=df)
summary(fit,test="Wilks")
#can reproduce the p-value from Wilks lambda by the following code
Wilks=prod(1/(1+eigen(S)$values))
h=length(levels(Group))-1 # Number of groups -1
p=2 #Number of dependent variables
n=nrow(df) # Sample size
e=n-h-p
f=e-0.5*(p-h-1)
g=(p*h-2)/2
if(p^2+h^2-5>0){
  t=sqrt( (p^2*h^2-4)/ (p^2+h^2-5) )
} else {
  t=1
}
F=( (f*t-g)*(1-Wilks^(1/t)) ) / (p*h*Wilks^(1/t) )
1-pf(F,p*h ,f*t-g) # Compute p-value from f-distribution