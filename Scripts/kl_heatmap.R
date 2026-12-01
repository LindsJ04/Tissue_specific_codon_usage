install.packages(pheatmap)
library(pheatmap)

freq_data=read.csv('kl_results.txt',sep = '\t') 
freq_num <- data.matrix(freq_data[,2:17])



rownames(freq_num) <- freq_data$Gene 

pheatmap(freq_num,scale = 'row')
