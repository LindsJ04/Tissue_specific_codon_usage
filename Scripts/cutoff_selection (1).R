library(philentropy)

kl <- read.table("kl_results_w_uni.txt", header=T, sep="\t", row.names=1)
kl <- kl[, -dim(kl)[2]]


cutoff <- 0.1
results <- list()
#original cutoff < 0.7
while(cutoff < 0.7) {
  kl.cutoff <- kl < cutoff
  kl.less <- apply(kl.cutoff, 1, sum)
  kl.tissue.uniq <- apply(kl.cutoff, 2, sum)
  kl.tissue.uniq <- c(cutoff, kl.tissue.uniq, sum(kl.less == 1), 
	sum(kl.tissue.uniq))
  results <- rbind(results, kl.tissue.uniq)
  if(cutoff < 0.6) {
	cutoff <- cutoff + 0.1
  } else if(cutoff < 0.68) {
	cutoff <- cutoff + 0.01
  } else {
	cutoff <- cutoff + 0.001
  }
}
rownames(results) <- results[,1]
results <- results[, -1]
colnames(results)[dim(kl)[2]+1] <- "sum"
colnames(results)[dim(kl)[2]+2] <- "total"
results

cutoff.uniq <- 0.693
apply(kl < cutoff.uniq, 2, sum)

tpm <- read.table("gene_total_tpm.txt", sep="\t", row.names=1, header=T)
tpm <- tpm[,-dim(tpm)[2]]
max.tpm <- apply(tpm, 1, max)
length(max.tpm)    # 57820
sum(max.tpm>0)     # 40529
max.tpm.genes <- names(max.tpm[max.tpm>1])
length(max.tpm.genes)    # 25981
kl.select <- kl[max.tpm.genes,]
dim(kl.select)		 # 25981 16
apply(kl.select < cutoff.uniq, 2, sum)

kl.S.min <- apply(kl.select, 1, min)
kl.S.max <- apply(kl.select, 1, max)
kl.S.diff <- kl.S.max - kl.S.min
hist(kl.S.diff, breaks=1000)
hist(kl.S.min, breaks=1000)
plot(kl.S.min, kl.S.diff)
plot(kl.S.min, kl.S.max)

tpm.prop <- t(apply(tpm[max.tpm.genes,], 1, proportions))
dim(tpm.prop) 		# 25981 16
ubiquitous <- rep(1/(dim(tpm.prop)[2]), dim(tpm.prop)[2])
kl.ub <- rep(0, dim(tpm.prop)[1])
for(i in 1:(dim(tpm.prop)[1])) {
  kl.ub[i] <- KL(rbind(tpm.prop[i,], ubiquitous), unit='log')[[1]]
}
names(kl.ub) <- rownames(tpm.prop)
plot(kl.S.diff, kl.ub)



