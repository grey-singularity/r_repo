#Supervised Machine Learning 
#Classification with LDA 
Temp=c(36.0, 37.2, 36.5, 39.4, 39.6, 40.7,37.6, 42.2, 38.5, 39.4, 38.6, 42.7)
CRP=c(40.0, 11.1, 30.0, 21.4, 10.7, 3.4,42.0, 31.1, 50.0, 60.4, 45.7, 17.3)
Group=factor(c(rep("Virus",6),rep("Bacteria",6)),levels=c("Virus","Bacteria"))
df=data.frame(CRP,Temp,Group)
par(mfrow=c(1,2))
stripchart(CRP~Group,data=df,ylim=c(0,80),ylab="CRP (mg/L)",vertical = TRUE,xlim=c(0.5,2.5))
stripchart(Temp~Group,data=df,ylim=c(35,43),ylab="Temp (C)",vertical = TRUE,xlim=c(0.5,2.5))
#separation between the groups. The code below computes and plots the discriminant scores. 
library(MASS)
fit = lda(Group ~ CRP + Temp, data=df)
alfa1= coef(fit)[1] # Weight for CRP
alfa2= coef(fit)[2] # Weight for Temp
D=alfa1*CRP+alfa2*Temp
df2=cbind(df,D)
stripchart(D~Group,data=df2,ylab="Discriminant scores",vertical = TRUE,xlim=c(0.5,2.5))
#A reasonable cutoff value is the mean of the mean discriminant scores of the two groups:
Mean1=tapply(df2$D,df2$Group,mean)
cut=mean(Mean1) # Cutoff value
abline(h=cut,col="red")
D_norm=as.numeric(predict(fit)$x) # Extract normalized discriminant scores
df3=cbind(df,D_norm)
Mean1=tapply(df3$D_norm,df3$Group,mean)
cut=mean(Mean1) # Threshold value
stripchart(D_norm~Group,data=df3,ylab="Discriminant scores", vertical = TRUE, xlim=c(0.5,2.5))
abline(h=cut,col="red")
#Accuracy
pred=predict(fit,df)$class # Predict based on our training data
CT = table(pred, df$Group)
CT # Print classification table
#the “confusionMatrix” function in the caret package:
#ROC curve
library(pROC)
roc1=roc(df3$Group, df3$D_norm)
plot(roc1)
#Changing the cutoff value
Score=predict(fit,df)$x # Extract discriminant score based on our training data
pred=ifelse(Score<0.3,"Virus","Bacteria") # Use cutoff value of 0.3
pred=factor(pred,levels=c("Virus","Bacteria")) # Use Virus as the first category
CT=table(pred, df$Group)
CT # Print classification table
sum(diag(CT))/sum(CT) # Calculate accuracy
#Probabilities
predict(fit)
Prob=predict(fit)$posterior[,2]
data.frame(df,D=round(D,1),Dnomr=round(D_norm,1),Prob=round(Prob,3))
#Validation of LDA
#The hold-out method
set.seed(1980)
ind_virus=sample(1:6)
ind_virus # Print
ind_bacteria=sample(7:12)
ind_bacteria # Print
test_ind=c(ind_virus[1:2],ind_bacteria[1:2])
test_ind # Print
#can use these to select the rows that should be set aside for the test group:
test_data=df[test_ind,]
test_data # Print test data
##
train_data=df[-test_ind,]
train_data
#now use the training data to train the model:
fit=lda(Group ~ CRP + Temp, data=train_data)
#the test data in the “predict” function to see how well the model predicts these data points with known class
pred=predict(fit, test_data)$class
tab=table(pred, test_data$Group)
tab
#the “confusionMatrix” function
library(caret)
confusionMatrix(data=pred,reference=test_data$Group,positive="Bacteria")
#Cross-validation
fit=lda(Group ~ CRP + Temp ,data=df,CV=TRUE)
#The predictions based on LOOCV can be printed by
fit$class
###
CT=table(fit$class, df$Group)
CT
##
Accuracy=sum(diag(CT))/sum(CT)
Accuracy
#Predict with LDA
fit=lda(Group ~ CRP + Temp ,data=df)
new=data.frame(CRP=70,Temp=40)
predict(fit, new)
###
new=data.frame(CRP=24,Temp=40)
predict(fit, new)
#LDA on more than two groups
library(MASS)
(fit = lda(Species ~., data=iris))
D1=as.numeric(predict(fit)$x[,1]) # Discriminant function 1
D2=as.numeric(predict(fit)$x[,2]) # Discriminant function 2
plot(D1,D2,col=iris$Species)
legend("topright", legend=levels(iris$Species),pch=1, col=1:3)
pred=predict(fit,iris,dimen=1)$class # Predict based on our training data
CT=table(pred, iris$Species)
CT
accuracy=sum(diag(CT))/sum(CT)
accuracy
#Predict
new=data.frame(Sepal.Length=5,Sepal.Width=4,Petal.Length=3,Petal.Width=1)
predict(fit,new,dimen=1)
#Using the caret package for validation
set.seed(15)
library(caret)
index=createDataPartition(y=iris$Species, p=0.7, list=FALSE)
train=iris[index,]
test=iris[-index,]
modelLookup("lda")

fit = train(Species ~ ., data=train, method="lda",
  trControl = trainControl(method = "cv"))
fit$finalModel
lda(Species ~. ,data=train)
pred= predict(fit, test,dimen=1)
Tab=table(pred, test$Species)
Tab
sum(diag(Tab))/sum(Tab)
#Cross-validation
fit = train(Species ~ ., data=iris, method="lda",
            trControl = trainControl(method = "cv"))
fit$resample
fit$results
fit=train(Species ~ ., data=iris, method="lda",
          trControl = trainControl(method = "LOOCV",savePredictions = "final"))
Tab=table(fit$pred$pred, fit$pred$obs)
Tab
#Logistic regression 
rm(list=ls())
PSA=c(3.8, 3.4, 2.9, 2.8, 2.7, 2.1, 1.6,2.5, 2.0, 1.7, 1.4, 1.2, 0.9, 0.8)
Group=factor(rep(c("Cancer","Healthy"),c(7,7)),levels=c("Healthy","Cancer"))
df=data.frame(Group,PSA)
state=ifelse(Group=="Cancer",1,0) # Recode to Cancer -> 1, Healthy -> 0
plot(PSA,state,col=Group,xlab="PSA µg/L",ylab="Probability",xlim=c(0,5))
legend("bottomright",levels(Group),col=1:2,pch=1)
fit = glm(Group~PSA,data=df,family=binomial)
fit # Print output
a=coef(fit)[1] # Estimated value of a
b=coef(fit)[2] # Estimated value of b
x=seq=seq(0,5,0.1) # To generate a smooth curve
p=1/(1 + exp(-(a+b*x)))
lines(x,p,col="blue")
x=2 # PSA level
p=1/(1 + exp(-(a+b*x)))
as.numeric(p) # Print predicted value of p
new=data.frame(PSA=2)
predict(fit,newdata=new,type="response")
#Classifying
abline(h=0.5)
cutoff=0.5
PSA_threshold=(log(1/cutoff-1)+a)/-b
as.numeric(PSA_threshold) # Print cutoff for PSA
abline(v=PSA_threshold)
text(1,0.8,"FN",cex=2)
text(4,0.8,"TP",cex=2)
text(1,0.26,"TN",cex=2)
text(4,0.26,"FP",cex=2)
pred_prob=predict(fit,type="response")
round(pred_prob,2) 
pred_class=ifelse(pred_prob<=0.5,"Healthy","Cancer")
pred_class
pred_class=factor(pred_class,levels=c("Healthy","Cancer"))
CT=table(pred_class, Group)
CT
pred_class=ifelse(pred_prob<=0.2,"Healthy","Cancer")
pred_class=factor(pred_class,levels=c("Healthy","Cancer"))
CT=table(pred_class, Group)
CT
library(pROC)
roc1=roc(df$Group, pred_prob)
plot(roc1)
data.frame(roc1$thresholds,roc1$sensitivities,roc1$specificities)
#Multiple logistic regression
rm(list=ls())
Temp=c(36.0, 37.2, 36.5, 39.4, 39.6, 40.7,37.6, 42.2, 38.5, 39.4, 38.6, 42.7)
CRP=c(40.0, 11.1, 30.0, 21.4, 10.7, 3.4,42.0, 31.1, 50.0, 60.4, 45.7, 17.3)
Group=factor(c(rep("Virus",6),rep("Bacteria",6)),levels=c("Virus","Bacteria"))
df=data.frame(CRP,Temp,Group)
fit=glm(Group~Temp+CRP,data=df,family=binomial)
fit
pred_prob=predict(fit,type="response")
pred_class=ifelse(pred_prob<0.5,"Virus","Bacteria")
pred_class=factor(pred_class,levels=c("Virus","Bacteria"))
table(pred_class, Group) # Print confusion matrix
#Using logistic regression to simplify the model
rm(list=ls())
df_iris=iris[(iris$Species !="setosa"),] # Remove Setosa
df_iris$Species=factor(df_iris$Species,levels=c("versicolor","virginica"))
###########
fit = glm(Species~.,data=df_iris,family=binomial)
summary(fit)
fit2=step(fit,direction="backward")
summary(fit2)
library(pROC)
pred_prob_full=predict(fit,type = "response")
roc(df_iris$Species, pred_prob_full)$auc
pred_prob_reduced=predict(fit2,type = "response")
roc(df_iris$Species, pred_prob_reduced)$auc
#Validation
#The hold-out method
set.seed(15)
library(caret)
index = createDataPartition(y=df_iris$Species, p=0.7, list=FALSE)
train = df_iris[index,]
test = df_iris[-index,]
modelLookup("glm")
fit = train(Species ~ ., data=train, method="glm",family="binomial",
            trControl = trainControl(method = "cv"))
fit$finalModel
fit$results
#fit = glm(Species~.,data=train,family=binomial) # To compare with
#summary(fit)
pred= predict(fit, test)
Tab=table(pred, test$Species)
Tab
sum(diag(Tab))/sum(Tab)
# Cross-validation
set.seed(8)
fit = train(Species ~ ., data=df_iris, method="glm",family="binomial",
            trControl = trainControl(method = "cv"))
fit$resample

fit$results
fit = train(Species ~ ., data=df_iris, method="glm",family="binomial",
            trControl = trainControl(method = "LOOCV",savePredictions = "final"))
Tab=table(fit$pred$pred, fit$pred$obs)
Tab
sum(diag(Tab))/sum(Tab)
#Decision trees 
rm(list=ls())
PSA=c(2.2,2.5,2.7,3.1,3.5,4.0,4.2,4.5,4.8)
Group=factor(c("NO","NO","NO","YES","NO","YES","YES","YES","YES"))
df=data.frame(PSA,Group)
Gini=NULL
N=nrow(df) # Total number of data points
for (i in 1:(N-1)){
  #Split data frame into two groups
  df1=df[1:i,]
  df2=df[(i+1):N,]
  # Check the size of the groups
  n1=length(df1$Group)
  n2=length(df2$Group)
  # Sum numb of NO and YES in each data frame
  n_NO_1=sum(df1$Group=="NO")
  n_YES_1=sum(df1$Group=="YES")
  n_NO_2=sum(df2$Group=="NO")
  n_YES_2=sum(df2$Group=="YES")
  # Calc Gini
  GiniT1=1-((n_NO_1/n1)^2+(n_YES_1/n1)^2)
  GiniT2=1-((n_NO_2/n2)^2+(n_YES_2/n2)^2)
  Gini[i]=(n1/N)*GiniT1+(n2/N)*GiniT2
}
round(Gini,2) # Print Gini
rm(list=ls())
PSA=c(2.2,2.5,2.7,3.1,3.5,4.0,4.2,4.5,4.8)
Group=factor(c("Healthy","Healthy","Healthy","Cancer","Healthy","Cancer","Cancer","Cancer","Cancer"
),levels=c("Healthy","Cancer"))
df=data.frame(PSA,Group)
library(rpart)
fit=rpart(Group~PSA,data=df,method="class",minsplit=1,parms = list(split = "gini"))
library(rpart.plot)
rpart.plot(fit,extra=1,digits=3)
plotcp(fit,las=1)
#Pruning and overfitting
plotcp(fit,las=1)
pt=prune(fit,cp=0.31)
rpart.plot(pt,extra=1,digits=3)
pred = predict(pt, type="class")
table(pred, Group) 
#Predict new cases 
new=data.frame(PSA=3.0)
predict(pt, type="class", newdata=new)
#Use the Iris data
library(rpart)
fit=rpart(Species~.,data=iris,method="class",minsplit=1,parms = list(split = "gini"),cp=0)
rpart.plot(fit,extra=1,digits=3)
plotcp(fit,las=1)
pt=prune(fit,cp=0.094)
rpart.plot(pt,extra=1,digits=3)
#Validation
#The hold-out method
set.seed(10)
library(caret)
index = createDataPartition(y=iris$Species, p=0.7, list=FALSE)
train = iris[index,]
test = iris[-index,]
fit=rpart(Species~.,data=train,method="class",minsplit=1,parms = list(split = "gini"),cp=0)
plotcp(fit,las=1)
pt=prune(fit,cp=0.11)
rpart.plot(pt,extra=1,digits=3)
pred=predict(pt, type="class", newdata=test)
(tab1=table(pred, test$Species))
(accuracy=sum(diag(tab1))/sum(tab1))
modelLookup("rpart")
set.seed(12)
cp_grid=data.frame(cp = fit$cp[,1]) # To try different models with different cp values
fit_train=train(Species ~ ., data=train, method="rpart",minsplit=1,parms = list(split = "gini"),cp=0,
                trControl=trainControl(method = "cv"), tuneGrid = cp_grid)
fit_train
rpart.plot(fit_train$finalModel,extra=1,digits=3)
pred=predict(fit_train,test)
Tab=table(pred, test$Species)
Tab
#Cross-validation
fit=rpart(Species~.,data=iris,method="class",minsplit=1,parms = list(split = "gini"),cp=0)
plotcp(fit,las=1)
set.seed(15)
cp_grid = data.frame(cp = 0.094)
fit_cross = train(Species ~ ., data=iris, method="rpart",minsplit=1,parms = list(split = "gini"),
                  trControl = trainControl(method = "cv"),tuneGrid = cp_grid)
fit_cross
#Random forest 
rm(list=ls()) # Clear environment
library(randomForest)
set.seed(1980) #For reproducibility
iris_RF = randomForest(Species~.,data=iris, ntree=100)
#Predict a new observation
new=data.frame(Sepal.Length=5.5,Sepal.Width=2,Petal.Length=3,Petal.Width=1.6)
predict(iris_RF,new)
#The OOB error rate is: 
plot(iris_RF)
legend("topright",c("Average","Setosa","Versicolor","Virginica"),lty=1:4,col=1:4)
#Selecting the number of trees
set.seed(1980) #For reproducibility
iris_RF = randomForest(Species~.,data=iris, ntree=1000)
plot(iris_RF)
#Confusion matrix
tab=iris_RF$confusion
tab
Accuracy=sum(diag(tab[,-4]))/sum(tab[,-4])
Accuracy
error_rate=1-Accuracy
error_rate
iris_RF$err.rate[1000,1]
set.seed(1980) #For reproducibility
iris_RF = randomForest(Species~.,data=iris, ntree=1000, importance=TRUE)
varImpPlot(iris_RF)
#Validation with the hold-out method
set.seed(10) #For reproducibility
library(caret)
index = createDataPartition(y=iris$Species, p=0.7, list=FALSE)
train = iris[index,]
test = iris[-index,]
iris_RF = randomForest(Species~.,data=train, ntree=1000)
pred=predict(iris_RF,test)
(tab1=table(pred, test$Species))
(accuracy=sum(diag(tab1))/sum(tab1))
modelLookup("rf")
set.seed(10) #For reproducibility
library(caret)
index = createDataPartition(y=iris$Species, p=0.7, list=FALSE)
train = iris[index,]
test = iris[-index,]
mtry_grid=expand.grid(mtry = c(1,2,3))
fit_train = train(Species ~ ., data=train, method="rf", ntree=1000,
                  trControl = trainControl(method = "cv"),tuneGrid = mtry_grid)
fit_train
iris_RF = randomForest(Species~.,data=train, ntree=1000, mtry=1)
pred=predict(iris_RF,test)
(tab1=table(pred, test$Species))
(accuracy=sum(diag(tab1))/sum(tab1))

