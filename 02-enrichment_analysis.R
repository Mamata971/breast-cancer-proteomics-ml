#Set working directory and read data
setwd("D:/Mamata Rai Uni Files/Thesis/To do list/Practice")
library(readxl)
df_raw <- read_excel("cancer_wide.xlsx", guess_max = 2000)
dim(df_raw)

#Extract protein columns
proteins <- df_raw[, 8:1470]
dim(proteins)

# Metadata
Sex    <- df_raw$Sex
table(Sex)
Cancer <- df_raw$Cancer_Meta
table(Cancer)

# Counts by sex & cancer type
table(Sex, Cancer)

#Filter for females
df <- proteins[Sex == "Female", ]
dim(df)

cancertypes <- Cancer[Sex == "Female"]

#Define breast vs control
type   <- "Breast"
groups <- factor(ifelse(cancertypes == type, type, "control"))
table(groups)



#Differential analysis: t-test per protein
pvals=NULL
diff=NULL
df=data.frame(df) # ensure it's a data.frame
dim(df)
#890 1463

for (i in 1:ncol(df)){
  pvals[i]=t.test(df[,i]~groups)$p.val
  diff[i]=mean(df[groups==type,i],na.rm=T)-mean(df[groups=="control",i],na.rm=T)
}

# Adjust p-values
p.adjusted <- p.adjust(pvals, method = "BH")

# Collect results
data <- data.frame(protein = colnames(df),difference = diff, pval = p.adjusted)
data
#Identify up-regulated proteins
up_regulated=data$protein[data$difference >  0 & data$pval < 0.05]
length(up_regulated)

# Background (universe)
Reference <- data$protein
length(Reference)

#GO enrichment for up-regulated proteins
library(clusterProfiler)
library(org.Hs.eg.db)

ego <- enrichGO(
  gene         = up_regulated,
  OrgDb        = org.Hs.eg.db,
  universe     = Reference,
  ont          = "BP",
  keyType      = "SYMBOL",
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

barplot(
  ego,
  showCategory = 10,
  label_format = 70,
  font.size    = 8
)

