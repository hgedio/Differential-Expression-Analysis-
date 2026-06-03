# Tutorial source: Rueda & Pereira (2015), edgeR DE Analysis
# https://bioconductor.org/packages/edgeR
#loading and reading the files
library(edgeR)

counts_matrix <- read.delim("~/Desktop/Desktop/Data Analysis Practice/RNA-seq/DifferentialExpressionPractice/GSE29968_raw_counts_GRCh38.p13_NCBI.tsv",
                            row.names = 1,
                            comment.char = "#")
Counts <- counts_matrix
colnames(Counts) <- c("16N", "16T", "18N", "18T", "19N", "19T")

dim(Counts)
head(Counts)

#Creating a DGEList object
dgList <- DGEList(counts=Counts, genes=rownames(Counts))

dgList
dgList$samples
head(dgList$counts)
head(dgList$genes)

#filtering to only retain genes that have at least 1cpm (count per million) represented in at least 2 samples
countsPerMillion <- cpm(dgList)
summary(countsPerMillion)

countCheck <- countsPerMillion > 1
head(countCheck)

keep <- which(rowSums(countCheck) >= 2)
dgList <- dgList[keep,]
summary(cpm(dgList))

#Normalization
dgList <- calcNormFactors(dgList, method = "TMM")

#Data exploration
plotMDS(dgList)

#Setting up the Model
sampleType <- rep("N", ncol(dgList))
sampleType[grep("T", colnames(dgList))] <- "T"

sampleReplicate <- paste("S", rep(1:3, each=2), sep = "")

designMat <- model.matrix(~sampleReplicate + sampleType)
designMat

#estimating Dispersions
dgList <- estimateGLMCommonDisp(dgList, design=designMat)                             
dgList <- estimateGLMTrendedDisp(dgList, design = designMat)
dgList <- estimateGLMTagwiseDisp(dgList, design = designMat)

plotBCV(dgList)

#Differential Expression to find the differentially expressed genes
fit <- glmFit(dgList, designMat)
lrt <- glmLRT(fit, coef = 4)

edgeR_results <- topTags(lrt, n = 15000)$table

save(edgeR_results, file = "~/Desktop/Desktop/Data Analysis Practice/RNA-seq/DifferentialExpressionPractice/edgeR_result.RData")

deGenes <- decideTests.DGEExact(lrt, p=0.001)
deGenes <- rownames(lrt)[as.logical(deGenes)]
plotSmear(lrt, de.tags = deGenes)
abline(h=c(-1,1), col=2)
