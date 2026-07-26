setwd("D:/Mamata Rai Uni Files/Thesis/To do list/Practice")
library(readxl)
df_raw <- read_excel("cancer_wide.xlsx",guess_max = 2000)
dim(df_raw)

#extract only proteins 
proteins=df_raw[,8:1470]
dim(proteins)

#Sex
Sex=df_raw$Sex
table(Sex)

#Cancer
Cancer=df_raw$Cancer_Meta
table(Cancer)

counts=table(Sex,Cancer)
counts

levels(factor(Cancer))
type="Breast" 

# Keep only female samples
df <- proteins[Sex == "Female", ]  
dim(df)
cancertypes <- Cancer[Sex == "Female"] 

# Create breast vs control groups
groups <- factor(ifelse(cancertypes == type, type, "control"))

# Check counts
table(groups)

#Create a balanced dataset by using undersampling.
ind=which(groups=="control")
set.seed(123)
sel_ind=sample(ind,sum(groups==type))

ind_type=which(groups==type)
ind_final=c(sel_ind,ind_type) 

groups_balanced=groups[ind_final]
table(groups_balanced)

proteins_balanced=proteins[ind_final,]
dim(proteins_balanced)

#Imputation
colSums(is.na(proteins_balanced))
cols_with_na <- colSums(is.na(proteins_balanced)) > 19
names(cols_with_na[cols_with_na])

#impute the missing values using k-nearest neighbors imputation
library(caret)
proteins_balanced=data.frame(proteins_balanced) # Tibble to data frame
pp <- preProcess(proteins_balanced,method = "knnImpute")
df_imputed <- predict(pp, proteins_balanced)
df_imputed[1:6,1:6]

final_df=data.frame(groups=groups_balanced,df_imputed)
dim(final_df)
#304 1464
final_df[1:6,1:6]

#Train and test dataset
#split the data into training and test datasets using a 70:30 split as follows
set.seed(1234)
ind = createDataPartition(final_df$groups, p = 0.7, list=FALSE)
train = final_df[ind,]
table(train$groups)
test = final_df[-ind,]
table(test$groups)


#preprocessing and cross-validation setup before applying ML
set.seed(123)
#Creating Cross-Validation Folds
folds <- createFolds(train$groups, k = 5, returnTrain = TRUE)
#Define Cross-Validation Control
cv_control <- trainControl(
  method = "cv",
  number = 5,
  index = folds
)

#Explicit preprocessing
preproc <- preProcess(train[, -which(names(train) == "groups")],
                      method = c("center", "scale"))
#Apply Scaling to Training Data
train_scaled <- predict(preproc, train)

#Train Elastic Net 
set.seed(123)

enr_model <- train(
  groups ~ .,
  data = train_scaled,
  method = "glmnet",
  trControl = cv_control,
  tuneLength = 10
)
enr_model

#Extract variable importance from the model
enr_imp <- varImp(enr_model)$importance
enr_imp <- data.frame(enr_imp)
# Create Overall importance (mean of class columns)
enr_imp$Overall <- rowMeans(enr_imp)
enr_imp$Overall
# Sort by Overall importance descending
top30_enr <- enr_imp[order(enr_imp$Overall, decreasing = TRUE), , drop = FALSE]

top30_enr=top30_enr[1:30,,drop = FALSE]
top30_enr
#lollipop plot of the 30 most important proteins
data=data.frame(Protein=row.names(top30_enr),top30_enr)
data$Protein=factor(data$Protein,levels=rev(data$Protein))
ggplot(data, aes(x = Protein, y = Overall)) +
  geom_segment(
    aes(x = Protein, xend = Protein, y = 0, yend = Overall),
    color = "skyblue", linewidth = 1.2
  ) +
  geom_point(color = "skyblue", size = 4, alpha = 0.7) +
  coord_flip() +
  labs(
    x = "Protein",
    y = "Overall"
  ) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10))


#RF
set.seed(123)
rf_model <- train(
  groups ~ .,
  data = train_scaled,
  method = "rf",
  trControl = cv_control,
  tuneLength = 5,
  ntree = 2000,
  importance = TRUE
)
rf_model

# Extract importance
rf_imp <- varImp(rf_model)$importance
# Add rownames as a column
rf_imp$Protein <- rownames(rf_imp)
# Create Overall importance (mean of class columns)
rf_imp$Overall <- rowMeans(rf_imp[, c("Breast", "control")])
# Sort by Overall importance descending
top30_rf <- head(rf_imp[order(rf_imp$Overall, decreasing = TRUE), ], 30)
top30_rf
##lollipop plot of the 30 most important proteins
data=data.frame(Protein=row.names(top30_rf),top30_rf)
data$Protein=factor(data$Protein,levels=rev(data$Protein))
ggplot(data, aes(x = Protein, y = Overall)) +
  geom_segment(aes(x = Protein, xend = Protein, y = 0, yend = Overall),
               color = "skyblue", linewidth = 1.2) +
  geom_point(color = "skyblue", size = 4, alpha = 0.7) +
  coord_flip() +
  labs(
    x = "Protein",
    y = "Overall"
  ) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10)) 

#SVM----------------------------------------------------------3

set.seed(123)
svm_model <- train(
  groups ~ .,
  data = train,
  method = "svmLinear",
  preProcess = c("center", "scale"),
  trControl = cv_control,
  tuneLength = 10
)
svm_model

# Extract importance
imp <- varImp(svm_model)$importance
# Add protein names
imp$Protein <- rownames(imp)
# Create Overall importance as mean of class columns
imp$Overall <- rowMeans(imp[, c("Breast", "control")])
# Sort by Overall importance descending
top30_svm <- head(imp[order(imp$Overall, decreasing = TRUE), ], 30)
top30_svm
##lollipop plot of the 30 most important proteins
data=data.frame(Protein=row.names(top30_svm),top30_svm)
data$Protein=factor(data$Protein,levels=rev(data$Protein))
ggplot(data, aes(x = Protein, y = Overall)) +
  geom_segment(aes(x = Protein, xend = Protein, y = 0, yend = Overall),
               color = "skyblue", linewidth = 1.2) +
  geom_point(color = "skyblue", size = 4, alpha = 0.7) +
  coord_flip() +
  labs(
    x = "Protein",
    y = "Overall"
  ) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10))

#Combining top 30 Proteins from 3ML
library(dplyr)
colnames(top30_rf)
colnames(top30_svm)
colnames(top30_enr)
# Prepare ENR table
top30_ENR <- top30_enr %>%
  mutate(Protein = rownames(top30_enr)) %>%
  rename(Importance_ENR = Overall) %>%
  select(Protein, Importance_ENR)

# prepare RF table
top30_RF <- top30_rf %>%
  mutate(Protein = rownames(top30_rf)) %>%
  rename(Importance_RF = Overall) %>%
  select(Protein, Importance_RF)

#Prepare SVM table
top30_SVM <- top30_svm %>%
  mutate(Protein = rownames(top30_svm)) %>%
  rename(Importance_SVM = Overall) %>%
  select(Protein, Importance_SVM)

# Merge ENR, RF, and SVM into a single table
top30_combined <- top30_ENR %>%
  full_join(top30_RF, by = "Protein") %>%
  full_join(top30_SVM, by = "Protein")


# Add Model_Count and Avg_Importance_penalized
top30_combined <- top30_combined %>%
  mutate(
    # Count how many models selected this protein
    Model_Count = rowSums(!is.na(select(., Importance_ENR, Importance_RF, Importance_SVM))),
    
    # Replace NA with 0 using ifelse, then average across 3 models
    Avg_Importance_penalized = (ifelse(is.na(Importance_ENR), 0, Importance_ENR) + 
                                  ifelse(is.na(Importance_RF),  0, Importance_RF)  + 
                                  ifelse(is.na(Importance_SVM), 0, Importance_SVM)) / 3
  ) %>%
  # Sort: first by model count, then by penalized average
  arrange(desc(Model_Count), desc(Avg_Importance_penalized))

# View full table
top30_combined
protein<-top30_combined$Protein
protein  #70 total proteins   

# Select top 30
top30_final <- top30_combined %>%
  slice_head(n = 30)

top30_final
top30 <- top30_final$Protein
top30   
#Top 10
top10_final <- top30_combined %>%
  slice_head(n = 10)
top10_final
top10<-top10_final$Protein
top10   

#VENN DIAGRAM
proteins_enr <- rownames(top30_enr)
proteins_rf  <- top30_rf$Protein
proteins_svm <- top30_svm$Protein
#Proteins shared by all three models
shared_all <- Reduce(intersect, list(proteins_enr, proteins_rf, proteins_svm))
shared_all
#Proteins shared by any two models
shared_ENR_RF <- intersect(proteins_enr, proteins_rf)
shared_ENR_SVM <- intersect(proteins_enr, proteins_svm)
shared_RF_SVM  <- intersect(proteins_rf, proteins_svm)

list(
  ENR_RF = shared_ENR_RF,
  ENR_SVM = shared_ENR_SVM,
  RF_SVM = shared_RF_SVM
)

library(VennDiagram)
library(grid)

grid.newpage()

venn.plot <- draw.triple.venn(
  area1 = length(proteins_enr),
  area2 = length(proteins_rf),
  area3 = length(proteins_svm),
  n12 = length(intersect(proteins_enr, proteins_rf)),
  n23 = length(intersect(proteins_rf, proteins_svm)),
  n13 = length(intersect(proteins_enr, proteins_svm)),
  n123 = length(Reduce(intersect, list(proteins_enr, proteins_rf, proteins_svm))),
  category = c("ENR", "RF", "SVM"),
  fill = c("pink", "green", "lightblue"),
  alpha = 0.5,
  cex = 1.5,        # 🔴 hides numbers
  cat.cex = 1.5
)

#Test the performance of the ENR model 
# TOP 10 proteins
# Training data
train_top10 <- train[, c("groups", top10)]
dim(train_top10)
# Test data
test_top10 <- test[, c("groups", top10)]
dim(test_top10)

set.seed(123)
model_enr1 <- train(groups ~ ., data = train_top10,
                    method = "glmnet",
                    trControl = cv_control,
                    tuneLength = 10)
model_enr1
#Predictions on test set
preds_enr1 <- predict(model_enr1, newdata = test_top10)
#Confusion matrix
Tab_enr1=table(preds_enr1, test$groups)
Tab_enr1
#Accuracy
Accuracy1=sum(diag(Tab_enr1))/sum(Tab_enr1)
Accuracy1
#Predicted probabilities for ROC
probs_enr1 <- predict(model_enr1, newdata = test_top10,type="prob")[,2]
results_prob_enr1=data.frame(prob=probs_enr1,groups=test_top10$groups)
#ROC curve
library(pROC)
roc_enr1=roc(results_prob_enr1$groups, results_prob_enr1$prob)
roc_enr1
plot(roc_enr1)
#CI
ci_enr1=ci.auc(roc_enr1, method = "delong")
print(ci_enr1)
#threshold using Younden's index
coords(roc_enr1,"best", best.method="youden",transpose = FALSE)

  
#Top 30 proteins
# Training data
train_top30 <- train[, c("groups", top30)]
dim(train_top30)
# Test data
test_top30 <- test[, c("groups", top30)]
dim(test_top30)

set.seed(123)
model_enr2 <- train(groups ~ ., data = train_top30,
                    method = "glmnet",
                    trControl = cv_control,
                    tuneLength = 10)
model_enr2
#use the test data to evaluate the performance of the model
preds_enr2 <- predict(model_enr2, newdata = test_top30)
#by computing a confusion matrix 
Tab_enr2=table(preds_enr2, test$groups)
Tab_enr2
#and the accuracy
Accuracy_enr2<-sum(diag(Tab_enr2))/sum(Tab_enr2)
Accuracy_enr2

#Predict class probabilities
probs_enr2 <- predict(model_enr2, newdata = test_top30,type="prob")[,2]
#Combine probabilities with true labels
results_prob_enr2=data.frame(prob=probs_enr2,groups=test_top30$groups)

library(pROC)
roc_enr2=roc(results_prob_enr2$groups, results_prob_enr2$prob)
roc_enr2
plot(roc_enr2)
#CI
ci_enr2=ci.auc(roc_enr2, method = "delong")
print(ci_enr2)
#threshold using Younden's index
coords(roc_enr2,"best", best.method="youden",transpose = FALSE)

#TOP70 proteins
# Training data
train_top70 <- train[, c("groups", protein)]
dim(train_top70)
# Test data
test_top70 <- test[, c("groups", protein)]
dim(test_top70)

set.seed(123)
model_enr3 <- train(groups ~ ., data = train_top70,
                    method = "glmnet",
                    trControl = cv_control,
                    tuneLength = 10)
model_enr3
#predict the model using testing data
preds_enr3 <- predict(model_enr3, newdata = test_top70)
Tab_enr3=table(preds_enr3, test$groups)
Tab_enr3
Accuracy3=sum(diag(Tab_enr3))/sum(Tab_enr3)
probs_enr3 <- predict(model_enr3, newdata = test_top70,type="prob")[,2]
results_prob_enr3=data.frame(prob=probs_enr3,groups=test_top70$groups)
library(pROC)
roc_enr3=roc(results_prob_enr3$groups, results_prob_enr3$prob)
roc_enr3
plot(roc_enr3)
ci_enr3=ci.auc(roc_enr3, method = "delong")
print(ci_enr3)
coords(roc_enr3,"best", best.method="youden",transpose = FALSE)


#check with all protein-----------------------------------------ALL
preds_ENR <- predict(enr_model, newdata = test)
Tab_ENR=table(preds_ENR, test$groups)
Tab_ENR
sum(diag(Tab_ENR))/sum(Tab_ENR)

probs_ENR <- predict(enr_model, newdata = test,type="prob")[,2]
results_prob_ENR=data.frame(prob=probs_ENR,groups=test$groups)
library(pROC)
roc_ENR=roc(results_prob_ENR$groups, results_prob_ENR$prob)
roc_ENR
plot(roc_ENR)
ci_ENR=ci.auc(roc_ENR, method = "delong")
print(ci_ENR)
coords(roc_ENR,"best", best.method="youden",transpose = FALSE)

library(pROC)
# Plot all ROC 
plot(
  roc_ENR,
  col = "black",
  lwd = 2,
  main = "ENR",
  print.auc = FALSE,
  legacy.axes = TRUE
)

# Add the other ROCs with fixed colors
plot(roc_enr1, col = "red", lwd = 2, add = TRUE, print.auc = FALSE)
plot(roc_enr2, col = "blue", lwd = 2, add = TRUE, print.auc = FALSE)
plot(roc_enr3, col = "green", lwd = 2, add = TRUE, print.auc = FALSE)

# Add a legend manually with AUC values
legend(
  "bottomright",
  legend = c(
    
    paste("ROC 10, AUC =", round(auc(roc_enr2), 3)),
    paste("ROC 30, AUC =", round(auc(roc_enr1), 3)),
    paste("ROC 70, AUC =", round(auc(roc_enr3), 3)),
    paste("ROC all, AUC =", round(auc(roc_ENR), 3))
  ),
  col = c("blue","red", "green","black"),
  lwd = 1,cex = 0.5
)


#RF Model
library(randomForest)
library(caret)
#Top 10 proteins
set.seed(123)
model_rf1 <- train(
  groups ~ .,
  data = train_top10,
  method = "rf",
  trControl = cv_control,
  tuneLength = 5,
  ntree = 2000,
  importance = TRUE
)
model_rf1
#evaluation in test data
preds_rf1 <- predict(model_rf1, newdata = test_top10)
#Confusion matrix
Tab_rf1=table(preds_rf1, test$groups)
Tab_rf1
#accuracy
sum(diag(Tab_rf1))/sum(Tab_rf1)
probs_rf1 <- predict(model_rf1, newdata = test_top10,type="prob")[,2]
results_prob_rf1=data.frame(prob=probs_rf1,groups=test_top10$groups)
library(pROC)
roc_rf1=roc(results_prob_rf1$groups, results_prob_rf1$prob)
roc_rf1
plot(roc_rf1)
#CI
ci_rf1 <- ci.auc(roc_rf1, method = "delong")
print(ci_rf1)
coords(roc_rf1,"best", best.method="youden",transpose = FALSE)

# Top 30 proteins
set.seed(123)
model_rf2 <- train(
  groups ~ .,
  data = train_top30,
  method = "rf",
  trControl = cv_control,
  tuneLength = 5,
  ntree = 2000,
  importance = TRUE
)
model_rf2
#evaluation using test data
preds_rf2 <- predict(model_rf2, newdata = test_top30)
Tab_rf2=table(preds_rf2, test$groups)
Tab_rf2
sum(diag(Tab_rf2))/sum(Tab_rf2)

probs_rf2 <- predict(model_rf2, newdata = test_top30,type="prob")[,2]
results_prob_rf2=data.frame(prob=probs_rf2,groups=test_top30$groups)
library(pROC)
roc_rf2=roc(results_prob_rf2$groups, results_prob_rf2$prob)
roc_rf2
plot(roc_rf2)
#CI
ci_rf2 <- ci.auc(roc_rf2, method = "delong")
print(ci_rf2)
coords(roc_rf2,"best", best.method="youden",transpose = FALSE)


#TOP 70 proteins
set.seed(123)
model_rf3 <- train(
  groups ~ .,
  data = train_top70,
  method = "rf",
  trControl = cv_control,
  tuneLength = 5,
  ntree = 2000,
  importance = TRUE
)
model_rf3

preds_rf3 <- predict(model_rf3, newdata = test_top70)
Tab_rf3=table(preds_rf3, test$groups)
Tab_rf3
sum(diag(Tab_rf3))/sum(Tab_rf3)
probs_rf3 <- predict(model_rf3, newdata = test_top70,type="prob")[,2]
results_prob_rf3=data.frame(prob=probs_rf3,groups=test_top70$groups)
library(pROC)
roc_rf3=roc(results_prob_rf3$groups, results_prob_rf3$prob)
roc_rf3
plot(roc_rf3)
ci_rf3 <- ci.auc(roc_rf3, method = "delong")
print(ci_rf3)
coords(roc_rf3,"best", best.method="youden",transpose = FALSE)


#check with all protein-----------------------------------------ALL
preds_RF <- predict(rf_model, newdata = test)
Tab_RF=table(preds_RF, test$groups)
Tab_RF
sum(diag(Tab_RF))/sum(Tab_RF)
probs_FR <- predict(rf_model, newdata = test,type="prob")[,2]
results_prob_RF=data.frame(prob=probs_FR,groups=test$groups)
library(pROC)
roc_RF=roc(results_prob_RF$groups, results_prob_RF$prob)
roc_RF
plot(roc_RF)
ci_RF <- ci.auc(roc_RF, method = "delong")
print(ci_RF)
coords(roc_RF,"best", best.method="youden",transpose = FALSE)

library(pROC)
# Plot all ROC 
plot(
  roc_RF,
  col = "black",
  lwd = 2,
  main = "RF",
  print.auc = FALSE,
  legacy.axes = TRUE
)

# Add the other ROCs with fixed colors
plot(roc_rf1, col = "red", lwd = 2, add = TRUE, print.auc = FALSE)
plot(roc_rf2, col = "blue", lwd = 2, add = TRUE, print.auc = FALSE)
plot(roc_rf3, col = "green", lwd = 2, add = TRUE, print.auc = FALSE)

# Add a legend manually with AUC values
legend(
  "bottomright",
  legend = c(
    
    paste("ROC 10, AUC =", round(auc(roc_rf2), 3)),
    paste("ROC 30, AUC =", round(auc(roc_rf1), 3)),
    paste("ROC 70, AUC =", round(auc(roc_rf3), 3)),
    paste("ROC all, AUC =", round(auc(roc_RF), 3))
  ),
  col = c("blue","red", "green","black"),
  lwd = 2,cex = 0.7
)



#SVM Model
cv_control_svm <- trainControl(
  method = "cv",
  number = 5,
  classProbs = TRUE,
  savePredictions = "final"
)
# Train SVM model with linear kernel
set.seed(123)  # reproducibility

model_svm1 <- train(
  groups ~ .,
  data = train_top30,
  method = "svmRadial",
  preProcess = c("center", "scale"),
  trControl = cv_control_svm,
  tuneLength = 10
)

model_svm1
#evaluation on test data
preds_svm1 <- predict(model_svm1, newdata = test_top30)
# Confusion matrix
Tab_svm1 <- table(preds_svm1, test_top30$groups)
print(Tab_svm1)
# Accuracy
accuracy <- sum(diag(Tab_svm1)) / sum(Tab_svm1)
accuracy

# Predicted probabilities for ROC / violin plot
probs_svm1 <- predict(model_svm1,newdata = test_top30,type = "prob")[, 2]
results_prob_svm1 <- data.frame(prob   = probs_svm1,groups = test_top30$groups)

#ROC curve
library(pROC)
roc_svm1 <- roc(
  response  = results_prob_svm1$groups,
  predictor = results_prob_svm1$prob
)

auc(roc_svm1)
plot(roc_svm1)
ci_svm1 <- ci.auc(roc_svm1, method = "delong")
print(ci_svm1)
#threshold using Youden's index
coords(roc_svm1, "best", best.method = "youden", transpose = FALSE)

#------------------------------------10 protein
# Train SVM model with linear kernel
set.seed(123)  # reproducibility
model_svm2 <- train(
  groups ~ .,
  data = train_top10,
  method = "svmRadial",
  preProcess = c("center", "scale"),
  trControl = cv_control_svm,
  tuneLength = 10
)

model_svm2

#Predictions on test set
preds_svm2 <- predict(model_svm2, newdata = test_top10)
# Confusion matrix
Tab_svm2 <- table(preds_svm2, test_top10$groups)
print(Tab_svm2)
# Accuracy
accuracy <- sum(diag(Tab_svm2)) / sum(Tab_svm2)
accuracy

# Predicted probabilities for ROC / violin plot
probs_svm2 <- predict(model_svm2,newdata = test_top10,type = "prob")[, 2]
results_prob_svm2 <- data.frame(prob   = probs_svm2,groups = test_top10$groups)

#ROC curve
library(pROC)
roc_svm2 <- roc(
  response  = results_prob_svm2$groups,
  predictor = results_prob_svm2$prob
)

auc(roc_svm2)
plot(roc_svm2)
ci_svm2 <- ci.auc(roc_svm2, method = "delong")
print(ci_svm2)
#threshold using Youden's index
coords(roc_svm2, "best", best.method = "youden", transpose = FALSE)

#-------------------------------------------------------------------70 protein
# Train SVM model with linear kernel
set.seed(123)  # reproducibility
model_svm3 <- train(
  groups ~ .,
  data = train_top70,
  method = "svmRadial",
  preProcess = c("center", "scale"),
  trControl = cv_control_svm,
  tuneLength = 10
)

model_svm3
#Predictions on test set
preds_svm3 <- predict(model_svm3, newdata = test_top70)
# Confusion matrix
Tab_svm3 <- table(preds_svm3, test_top70$groups)
print(Tab_svm3)
# Accuracy
accuracy <- sum(diag(Tab_svm3)) / sum(Tab_svm3)
accuracy

# Predicted probabilities for ROC / violin plot
probs_svm3 <- predict(model_svm3, newdata = test_top70,type = "prob")[, 2]
results_prob_svm3 <- data.frame(prob   = probs_svm3,groups = test_top70$groups)

#ROC curve
library(pROC)
roc_svm3 <- roc(
  response  = results_prob_svm3$groups,
  predictor = results_prob_svm3$prob
)

auc(roc_svm3)
plot(roc_svm3)
ci_svm3 <- ci.auc(roc_svm3, method = "delong")
print(ci_svm3)
#threshold using Youden's index
coords(roc_svm3, "best", best.method = "youden", transpose = FALSE)


#---------------------------------------------------------ALL
set.seed(123)  # reproducibility
model_SVM <- train(
  groups ~ .,
  data = train,
  method = "svmRadial",
  preProcess = c("center", "scale"),
  trControl = cv_control_svm,
  tuneLength = 10
)

model_SVM

#Predictions on test set
preds_SVM <- predict(svm_model, newdata = test)
# Confusion matrix
Tab_SVM <- table(preds_SVM, test$groups)
print(Tab_SVM)

# Accuracy
accuracy <- sum(diag(Tab_SVM)) / sum(Tab_SVM)
accuracy

# Predicted probabilities for ROC / violin plot
probs_SVM <- predict(model_SVM,newdata = test,type = "prob")[, 2]
results_prob_SVM <- data.frame(prob   = probs_SVM,groups = test$groups)

#ROC curve
library(pROC)
roc_SVM <- roc(
  response  = results_prob_SVM$groups,
  predictor = results_prob_SVM$prob
)

auc(roc_SVM)
plot(roc_SVM)
ci_SVM<- ci.auc(roc_SVM, method = "delong")
print(ci_SVM)

#threshold using Youden's index
coords(roc_SVM, "best", best.method = "youden", transpose = FALSE)


library(pROC)

# Plot all ROC 
plot(
  roc_SVM,
  col = "black",
  lwd = 2,
  main = "SVM",
  print.auc = FALSE,
  legacy.axes = TRUE
)

# Add the other ROCs with fixed colors
plot(roc_svm1, col = "red", lwd = 2, add = TRUE, print.auc = FALSE)
plot(roc_svm2, col = "blue", lwd = 2, add = TRUE, print.auc = FALSE)
plot(roc_svm3, col = "green", lwd = 2, add = TRUE, print.auc = FALSE)

# Add a legend manually with AUC values
legend(
  "bottomright",
  legend = c(
    
    paste("ROC 10, AUC =", round(auc(roc_svm2), 3)),
    paste("ROC 30, AUC =", round(auc(roc_svm1), 3)),
    paste("ROC 70, AUC =", round(auc(roc_svm3), 3)),
    paste("ROC all, AUC =", round(auc(roc_SVM), 3))
  ),
  col = c("blue","red", "green","black"),
  lwd = 2,cex = 0.7
)