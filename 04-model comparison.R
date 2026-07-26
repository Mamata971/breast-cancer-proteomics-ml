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

# Create disease vs control groups
groups <- factor(ifelse(cancertypes == type, type, "control"))
#Check counts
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
proteins_balanced=data.frame(proteins_balanced) # Tabble to data frame
pp <- preProcess(proteins_balanced,method = "knnImpute")
df_imputed <- predict(pp, proteins_balanced)
final_df <- data.frame(groups = groups_balanced,
                       df_imputed)
dim(final_df)


#model comparison 
set.seed(1)
cv_control <- trainControl(method = "repeatedcv",
                           number = 10,
                           repeats = 20)
library(randomForest)
RF_model <- train(groups ~ .,
                  data = final_df,
                  method = "rf",
                  trControl = cv_control,
                  ntree = 200,  
                  importance = TRUE)

library(glmnet)
ENR_model <- train(groups ~ .,
                   data = final_df,
                   method = "glmnet",
                   trControl = cv_control)


library(e1071)
SVM_model <- train(groups ~ .,
                   data = final_df,
                   method = "svmRadial",
                   preProcess = c("center", "scale"),
                   trControl = cv_control)


# Collect data for plotting
results <- resamples(list(ENR = ENR_model,
                          RF  = RF_model,SVM = SVM_model))
summary(results)
#Boxplot to visualize performance comparison
bwplot(results)

# Add these too:
dotplot(results)           # easier to compare means
splom(results)             # correlation between models



# Statistical comparison of models
model_diffs <- diff(results)

summary(model_diffs)

bwplot(model_diffs)
dotplot(model_diffs)
summary(model_diffs)$statistics