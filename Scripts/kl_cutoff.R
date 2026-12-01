kl = read.csv('kl_results.txt',sep='\t')

kl_rows = length(kl[,2])
kl_columns = ncol(kl) - 1
kl <- kl[,1:kl_columns]

kl_list <- list()

for (column in 2:kl_columns){
  #print(kl[,column])
  kls <- as.list(kl[,column])
  kl_list <- append(kl_list, kls)  
  #for (kl_r in 1:kl_rows){
    #print(kl_r)
    #kl_value <- kl[kl_r,column]
    #if (!(kl_value %in% kl_list)){
      #append(kl_list, kl_value)
    #}
    #else{
      #next
    #}
  #}
}

kl_list_single <- unique(kl_list)

kl_sort <- sort(unlist(kl_list_single))



tissues <- colnames(kl)

stop_kl <- vector()



for (cutoff in kl_sort){
  gene_names <- list()
  stop = FALSE
  #cutoff_kl <- subset(kl,colnames(kl) <= cutoff)
  #print(cutoff)
  for (t in 2:ncol(kl)){
    #print(t)
    genes <- subset(kl, kl[,t] <= cutoff)
    selected_genes <- genes[,1]
    #print(selected_genes)
    for (g_name in selected_genes){
      if (g_name %in% gene_names){
        stop = TRUE
        stop_kl <- cutoff
        break
        
    }
      else {
        gene_names <- append(gene_names, g_name)
    }
    }
   if (stop){
     break
   }  
  }
if (stop){
  break
}
}

write.table(stop_kl, file = 'kl_cutoff_single.txt', sep = "\t",
            row.names = TRUE, col.names = NA)