#MULTIVARIATE_Classification
rm(list=ls()) # Clear memory
C=c(3.8, 3.4, 2.9, 2.8, 2.7, 2.1, 1.6) # Cancer
H=c(2.5, 2.0, 1.7, 1.4, 1.2, 0.9, 0.8) # Healthy
PSA=c(C,H)
Group=factor(rep(c("Cancer","Healthy"),c(7,7)),levels=c("Healthy","Cancer"))
df=data.frame(Group,PSA)
Group
stripchart(PSA~Group,data=df,ylim=c(0,4),ylab=c("PSA (μg/L)"),vertical = T,xlim=c(0.7,2.3) ,las=1)
abline(v=1.5) # Add a vertical line in the plot
abline(h=2.3,lty=2,col="red") # Place a line in the figure that represents a cutoff value (2.3 µg/L)
#Confusion matrix in R
pred=factor(ifelse(df$PSA<2.3,"Healthy","Cancer"),levels=c("Healthy","Cancer"))
df=data.frame(df,pred)
df
tab = table(pred,Group)
tab
TP=tab[2,2] # True positive
FP=tab[2,1] # False positive
TN=tab[1,1] # True negative
FN=tab[1,2] # False negative
print(c(TP=TP,FP=FP,TN=TN,FN=FN))
#calculate the metrics for the predicted performance of our cutoff value:
Sensitivity=TP/(TP+FN)
Sensitivity
Specificity=TN/(TN+FP)
Specificity
Accuracy=(TP+TN)/(TP+TN+FP+FN) # or sum(diag(tab))/sum(tab)
Accuracy
pLR=Sensitivity/(1-Specificity) # Positive likelihood ratio
pLR
nLR=(1-Sensitivity)/Specificity # Negative likelihood ratio
nLR
Prevalence=(TP+FN)/(TP+FN+FP+TN) # Prevalence in sample
Prevalence
# Positive predictive value
PPV=(Sensitivity*Prevalence)/((Sensitivity*Prevalence)+(1-Specificity)*(1-Prevalence))
PPV
# Negative predictive value
NPV=(Specificity*(1-Prevalence))/(((1-Sensitivity)*Prevalence)+Specificity*(1-Prevalence))
NPV
##this can be automised way
library(caret)
confusionMatrix(data=pred,reference=Group, positive="Cancer")
#Prior probability and PPV
Prevalence=0.1
PPV=(Sensitivity*Prevalence)/((Sensitivity*Prevalence)+(1-Specificity)*(1-Prevalence))
PPV
NPV=(Specificity*(1-Prevalence))/(((1-Sensitivity)*Prevalence)+Specificity*(1-Prevalence))
NPV
#“confusionMatrix”
library(caret)
confusionMatrix(data=pred,reference=Group, positive="Cancer",prevalence=0.1)
#Using another cutoff value
stripchart(PSA~Group,data=df,ylim=c(0,4),ylab=c("PSA (μg/L)"),vertical = T,xlim=c(0.7,2.3) ,las=1)
abline(v=1.5) # Add a vertical line to the plot
abline(h=1.5,lty=2,col="red") # cutoff value
cutoff=1.5
pred=factor(ifelse(PSA<cutoff,"Healthy","Cancer"),levels=c("Healthy","Cancer"))
confusionMatrix(data=pred,reference=Group,positive="Cancer") 


#ROC curve 
rm(list=ls()) # Clear memory
C=c(3.8, 3.4, 2.9, 2.8, 2.7, 2.1, 1.6) # Cancer
H=c(2.5, 2.0, 1.7, 1.4, 1.2, 0.9, 0.8) # Healthy
PSA=c(C,H)
Group=factor(rep(c("Cancer","Healthy"),c(7,7)) ,levels=c("Healthy","Cancer"))
df=data.frame(Group,PSA)
# pROC package to generate an ROC curve with the function “roc”
library(pROC)
roc1=roc(Group, PSA)
data.frame(roc1$thresholds,roc1$sensitivities,roc1$specificities)
plot(roc1)
#Optimal cutoff value
coords(roc1,"best", best.method="youden",transpose = FALSE)
coords(roc1, "best", best.method="closest.topleft",transpose = FALSE)
#PPV and NPV
Prevalence=0.01
Sensitivity=roc1$sensitivities
Specificity=roc1$specificities
PPV=(Sensitivity*Prevalence)/((Sensitivity*Prevalence)+(1-Specificity)*(1-Prevalence))
NPV=(Specificity*(1-Prevalence))/(((1-Sensitivity)*Prevalence)+Specificity*(1-Prevalence))
data.frame(roc1$thresholds,PPV,NPV,Sensitivity,Specificity)
#The area under the ROC curve
roc1$auc
ci.auc(roc1)
wilcox.test(PSA~Group, exact=FALSE, correct=FALSE)
#Comparing ROC curves
rm(list=ls()) # Clear memory
Pet_width=iris[51:150,4] # Petal width for Versicolor and Virginica
Sep_width=iris[51:150,2] # Sepal width for Versicolor and Virginica
Species1=factor(iris$Species[51:150]) # Species class (Versicolor and Virginica)
(roc1=roc(Species1, Pet_width))
plot(roc1)
(roc2=roc(Species1, Sep_width))
lines(roc2,col="red")
legend("bottomright",c("Petal width","Sepal Width"),col=1:2,lty=1,lwd=2)
roc.test(roc1,roc2, paired=TRUE)
#Validation -Validation techniques - hold-out, crossvalidation, LOOCV
PL=iris[51:150,3]
Species=factor(iris[51:150,5])
df=data.frame(PL,Species)
stripchart(PL~Species,data=df,ylim=c(2.8,7),method="jitter",vertical = T,xlim=c(0.7,2.3) ,las=1)
cutoff=mean(tapply(PL,Species,mean))
abline(h=cutoff,lty=2,col="red") 
pred=factor(ifelse(PL<cutoff,"versicolor","virginica"))
table(pred,Species)
sum(diag(table(pred,Species)))/nrow(df)
#The hold-out method
set.seed(10)
sample(1:10)
set.seed(150)
ind_Versicolor=sample(1:50)
ind_Virginica=sample(51:100)
ind_train=c(ind_Versicolor[1:30],ind_Virginica[1:30])
ind_train
train=df[ind_train,]
nrow(train) # Check how many flowers we have in the training data
test=df[-ind_train,]
nrow(test)
#A simpler way to do the same thing is to use the function “createDataPartition” from the caret package:
library(caret)
set.seed(150)
ind = createDataPartition(df$Species, p = 0.6, list=FALSE)
training = df[ind,]
table(training$Species)
testing = df[-ind,]
table(test$Species)
#compute a cutoff based on the training data:
cutoff=mean(tapply(train$PL,train$Species,mean))
cutoff
# can separate the two species based on the test data set
pred=factor(ifelse(test$PL<cutoff,"versicolor","virginica"))
table(pred,test$Species)
sum(diag(table(pred, test$Species)))/nrow(test)
#Cross-validation
n=nrow(df) # Number of data points
pred=NULL # Create a vector to save predictions
for (i in 1:n){
  rm_data=df[i,] # Data point with row i will be removed
  new=df[-i,] # Create a new data frame without the data point i
  cutoff=mean(tapply(new$PL,new$Species,mean)) # Compute cutoff without data point
  pred[i]=ifelse(rm_data$PL<cutoff,"versicolor","virginica") # Predict
}
table(pred,Species)

sum(diag(table(pred, Species)))/nrow(df)

