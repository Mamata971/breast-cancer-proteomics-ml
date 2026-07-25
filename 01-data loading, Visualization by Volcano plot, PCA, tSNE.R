setwd("D:/Mamata Rai Uni Files/Thesis/To do list")

library(readxl)
df_raw <- read_excel("cancer_wide.xlsx",guess_max = 2000)
dim(df_raw)
df_raw[1:4,1:15]
#Changing categorical variables as factors
df_raw$Cancer_Meta=factor(df_raw$Cancer_Meta)
df_raw$Sex=factor(df_raw$Sex)
df_raw$Age=factor(df_raw$Age)
df_raw$Stage=factor(df_raw$Stage)
df_raw$Grade=factor(df_raw$Grade)
df_raw$Cancer=factor(df_raw$Cancer)

df_raw[1:4,1:10]

#extract only proteins 
proteins=df_raw[,8:1470]
dim(proteins)

#Sex
Sex=df_raw$Sex
table(Sex)

#Cancer
Cancer=df_raw$Cancer_Meta
table(Cancer)

levels(factor(Cancer))
type="Breast" 

# Keep only female samples
df <- proteins[Sex == "Female", ] 
cancertypes <- Cancer[Sex == "Female"] 

# Create breast vs control groups
groups <- factor(ifelse(cancertypes == type, type, "control"))
groups

# Check counts
table(groups)
dim(df)


#Volcano plot of only female samples

pvals=NULL
diff=NULL
df=data.frame(df) # Convert table to data frame
for (i in 1:ncol(df)){
  pvals[i]=t.test(df[,i]~groups)$p.val
  diff[i]=mean(df[groups==type,i],na.rm=T)-mean(df[groups=="control",i],na.rm=T)
}
## Adjust p-values
p.adjusted=p.adjust(pvals,method="BH")
## Collect results
data <- data.frame(protein = colnames(df),difference = diff, pval = p.adjusted)
data
up_regulated=data$protein[data$difference >  0 & data$pval < 0.05]
length(up_regulated)

down_regulated=data$protein[data$difference <  0 & data$pval < 0.05]
length(down_regulated)

non_significant = data$protein[data$pval >= 0.05]
length(non_significant)

diff_cutoff <- 0 
p_cutoff <- 0.05

data$negLog10P <- -log10(data$pval)
data$category <- "Not significant"
data$category[data$difference >  diff_cutoff & data$pval < p_cutoff] <- "Upregulated"
data$category[data$difference < - diff_cutoff & data$pval < p_cutoff] <- "Downregulated"
head(data)

data=data[order(data$pval),]
head(data)
tail(data)

down15=data[data$category=="Downregulated",][1:15,]
down15
up15=data[data$category=="Upregulated",][1:15,]
up15
updown=rbind(up15,down15)
updown

#volcano plot 
library(ggplot2)
library(ggrepel)

ggplot(data, aes(x = difference, y = negLog10P)) +
  geom_point(aes(color = category)) +
  scale_color_manual(values = c("Upregulated" = "red","Downregulated" = "skyblue","Not significant" = "grey")) +
  geom_vline(xintercept = c(-diff_cutoff, diff_cutoff), linetype = "dashed") +
  geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed") +
  # Add protein names of top 15
  geom_text_repel(
    data = updown,
    aes(x = difference, y = negLog10P, label = protein),
    segment.color = "black",   # line color
    segment.size = 0.2,        # thin line
    segment.alpha = 0.5,        # transparency
    box.padding = 0.3,
    size = 1.8,
    min.segment.length = 0,    # always draw a line, even if short
  ) +
  labs(x = "Difference", y = "-log10(p-value)",
       title = type) +
  theme_minimal()



#PCA plot of only female samples
#remove protein with missing values
df <- df[, colSums(is.na(df)) == 0]
#scale and run PCA
pca <- prcomp(df, scale. = TRUE)
summary(pca)


#creat pca data frame
pca_df <- data.frame(
  PC1 = pca$x[,1],
  PC2 = pca$x[,2],
  Cancer = cancertypes
)

#heighlight breast vs other 
pca_df$Group <- ifelse(pca_df$Cancer == "Breast", "Breast", "Other cancers")
pca_df$Group <- factor(pca_df$Group)
table(pca_df$Group)

#plot pca
library(ggplot2)

p1=ggplot(pca_df, aes(PC1, PC2, color = Group)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c("Breast" = "red", "Other cancers" = "grey")) +
  labs(
    title = "PCA of Female Samples",
    subtitle = "Breast vs Other Female Cancers",
    x = paste0("PC1 (", round(summary(pca)$importance[2,1]*100, 1), "%)"),
    y = paste0("PC2 (", round(summary(pca)$importance[2,2]*100, 1), "%)")
  ) +
  theme_minimal()
p1



#t-SNE
#scale data
df_scaled <- scale(df)

#Reduce dimensions with PCA (recommended before t-SNE)
pca_tsne <- prcomp(df_scaled, center = TRUE, scale. = FALSE)

# Use first 30 PCs
pca_scores <- pca_tsne$x[, 1:30]
#Run t-SNE
library(Rtsne)
set.seed(123)   # for reproducibility
tsne <- Rtsne(
  pca_scores,
  perplexity = 30,
  theta = 0.5,
  verbose = TRUE
)


#creat t-SNE dataframe 
tsne_df <- data.frame(
  tSNE1 = tsne$Y[,1],
  tSNE2 = tsne$Y[,2],
  Cancer = cancertypes
)

tsne_df$Group <- ifelse(tsne_df$Cancer == "Breast", "Breast", "Other cancers")
tsne_df$Group <- factor(tsne_df$Group)

#plot t-SNE
library(ggplot2)

p2=ggplot(tsne_df, aes(tSNE1, tSNE2, color = Group)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c("Breast" = "red", "Other cancers" = "grey")) +
  theme_minimal() +
  labs(
    title = "t-SNE of Female Samples",
    subtitle = "Breast vs Other Female Cancers"
  )
p2


