#freq_file = open('shared_transcripts_heart_lung_tpm_1.txt','r')
from scipy.special import rel_entr
import pandas as pd
#Need to connect each transcript with its respective gene, have shared transcript code written if needed
def obtain_gene_tpm_and_gene_tpm_total(tpm_file,transcript_TPM_dict): #,usable_transcript_and_tpm
 #use total_tpm_dict when finding gene KL instead of transcript KL (transcript_TPM_dict)
 gene_transcript_dict = {}

 transcript_gene_dict = {}

 #transcript_TPM_dict ={}

 #shared_gene_transcript_dict = {}
 
 for transcripts in tpm_file:
  #print(transcripts)
  if 'ENST' in transcripts: #creating the overall dictionaries that hold the genes, transcripts, and TPMS for easier access
   transcript_tpms = transcripts.split()
   #print(transcript_tpms)
   transcript_gene_dict[transcript_tpms[0]] = transcript_tpms[1]
   transcript_TPM_dict[transcript_tpms[0]] = [float(transcript_tpms[5])] #remember when creating a list you have to use []
   #usable_transcript_and_tpm[transcript_tpms[0]] = [float(transcript_tpms[5])]
   
   '''if transcript_tpms[1] in gene_transcript_dict.keys(): #This section is for finding the genes
    gene_transcript_dict[transcript_tpms[1]].append(transcript_tpms[0])
    
   elif transcript_tpms[1] not in gene_transcript_dict.keys():
    gene_transcript_dict[transcript_tpms[1]] = [transcript_tpms[0]]
  
   if transcript_tpms[1] in total_tpm_dict.keys():#creating the overall dictionaries that hold the genes overall tpm, should be able to use any of the files since they should all be organized the same
    pass
   
   elif transcript_tpms[1] not in total_tpm_dict.keys():
    total_tpm_dict[transcript_tpms[1]] = []'''
  
 '''for shared in shared_file: #Creating the shared dictionary
  if 'ENST' in shared:
   shared_transcripts = shared.split()
   
   if transcript_gene_dict[shared_transcripts[0]] in shared_gene_transcript_dict.keys():
    shared_gene_transcript_dict[transcript_gene_dict[shared_transcripts[0]]].append(shared_transcripts[0])
    
   elif transcript_gene_dict[shared_transcripts[0]] not in shared_gene_transcript_dict.keys():
    shared_gene_transcript_dict[transcript_gene_dict[shared_transcripts[0]]] = []'''
    
 #all_genes = list(total_tpm_dict.keys())
 #first_gene = all_genes[0] #pulling out the first gene to run the code to see if it works
 #print(first_gene)
 
 for specific_gene in gene_transcript_dict.keys():
  total_tpm = 0
  for specific_transcripts in gene_transcript_dict[specific_gene]: #here we will try to get the overall TPM for one gene
   total_tpm += transcript_TPM_dict[specific_transcripts]
  
  #print(specific_transcripts)
  #print(transcript_TPM_dict[specific_transcripts])
  #print(total_tpm) 
  total_tpm_dict[specific_gene].append(float(total_tpm))
  total_tpm = 0

def only_obtain_gene_tpm(tpm_file,transcript_TPM_dict): #, usable_tran_and_tpm
 #use total_tpm_dict when finding gene KL instead of transcript KL (transcript_TPM_dict)
 gene_transcript_dict = {}

 transcript_gene_dict = {}

 #transcript_TPM_dict ={}

 #shared_gene_transcript_dict = {}
 
 for transcripts in tpm_file:
  #print(transcripts)
  if 'ENST' in transcripts: #creating the overall dictionaries that hold the genes, transcripts, and TPMS for easier access
   transcript_tpms = transcripts.split()
   #print(transcript_tpms)
   transcript_gene_dict[transcript_tpms[0]] = transcript_tpms[1]
   #transcript_TPM_dict[transcript_tpms[0]] = float(transcript_tpms[5])
   
   #TPM = float(transcript_tpms[5])
   if transcript_tpms[0] in transcript_TPM_dict.keys():
    transcript_TPM_dict[transcript_tpms[0]].append(float(transcript_tpms[5]))
    
   elif transcript_tpms[0] not in transcript_TPM_dict.keys():
    transcript_TPM_dict[transcript_tpms[0]] = [float(transcript_tpms[5])]
   
   #This is used to just gather all transcripts and their tpms to start using cutoffs for restricting the transcripts we use.  
   #if transcript_tpms[0] in usable_tran_and_tpm.keys():
    #usable_tran_and_tpm[transcript_tpms[0]].append(float(transcript_tpms[5]))
    
   #elif transcript_tpms[0] not in usable_tran_and_tpm.keys():
    #usable_tran_and_tpm[transcript_tpms[0]] = [float(transcript_tpms[5])]
    
   '''if transcript_tpms[1] in gene_transcript_dict.keys():
    gene_transcript_dict[transcript_tpms[1]].append(transcript_tpms[0])
    
   elif transcript_tpms[1] not in gene_transcript_dict.keys():
    gene_transcript_dict[transcript_tpms[1]] = [transcript_tpms[0]]'''
  
 '''for shared in shared_file: #Creating the shared dictionary
  if 'ENST' in shared:
   shared_transcripts = shared.split()
   
   if transcript_gene_dict[shared_transcripts[0]] in shared_gene_transcript_dict.keys():
    shared_gene_transcript_dict[transcript_gene_dict[shared_transcripts[0]]].append(shared_transcripts[0])
    
   elif transcript_gene_dict[shared_transcripts[0]] not in shared_gene_transcript_dict.keys():
    shared_gene_transcript_dict[transcript_gene_dict[shared_transcripts[0]]] = []'''
    
 #all_genes = list(total_tpm_dict.keys())
 #first_gene = all_genes[0] #pulling out the first gene to run the code to see if it works
 #print(first_gene)
 '''for specific_gene in gene_transcript_dict.keys(): #Use this section for when you're looking for genes KL instead of transcript KL
  total_tpm = 0
  for specific_transcripts in gene_transcript_dict[specific_gene]: #here we will try to get the overall TPM for one gene
   total_tpm += transcript_TPM_dict[specific_transcripts]
  
  #print(specific_transcripts)
  #print(transcript_TPM_dict[specific_transcripts])
  #print(total_tpm) 
  total_tpm_dict[specific_gene].append(float(total_tpm))
  total_tpm = 0'''
  
###################################################################################################
adipose_tpm_file = open('./RSEM/isoform/adipose_paired_end_quals.isoforms.results','r')
adrenal_tpm_file = open('./RSEM/isoform/adrenal_paired_end_quals.isoforms.results','r')
brain_tpm_file = open('./RSEM/isoform/brain_paired_end_quals.isoforms.results','r')
breast_tpm_file = open('./RSEM/isoform/breast_paired_end_quals.isoforms.results','r')
colon_tpm_file = open('./RSEM/isoform/colon_paired_end_quals.isoforms.results','r')
heart_tpm_file = open('./RSEM/isoform/heart_paired_end_quals.isoforms.results','r')
kidney_tpm_file = open('./RSEM/isoform/kidney_paired_end_quals.isoforms.results','r')
leukocyte_tpm_file = open('./RSEM/isoform/leukocyte_paired_end_quals.isoforms.results','r')
liver_tpm_file = open('./RSEM/isoform/liver_paired_end_quals.isoforms.results','r')
lung_tpm_file = open('./RSEM/isoform/lung_paired_end_quals.isoforms.results','r')
lymph_node_tpm_file = open('./RSEM/isoform/lymph_node_paired_end_quals.isoforms.results','r')
ovary_tpm_file = open('./RSEM/isoform/overy_paired_end_quals.isoforms.results','r')
prostate_tpm_file = open('./RSEM/isoform/prostate_paired_end_quals.isoforms.results','r')
skeletal_muscle_tpm_file = open('./RSEM/isoform/skeletal_muscle_paired_end_quals.isoforms.results','r')
testis_tpm_file = open('./RSEM/isoform/testis_paired_end_quals.isoforms.results','r')
thyroid_tpm_file = open('./RSEM/isoform/thyroid_paired_end_quals.isoforms.results','r')

gene_total_tpm_dict = {}

#all_transcripts_with_tpm = {} #gathering all transcripts and their tpms

obtain_gene_tpm_and_gene_tpm_total(adipose_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(adrenal_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(brain_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(breast_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(colon_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(heart_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(kidney_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(leukocyte_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(liver_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(lung_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(lymph_node_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(ovary_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(prostate_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(skeletal_muscle_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(testis_tpm_file,gene_total_tpm_dict)
only_obtain_gene_tpm(thyroid_tpm_file,gene_total_tpm_dict)

#print(gene_total_tpm_dict) this works currently 
specific_file = open('ubiquitous_tissue_transcripts.txt','r')
specific_tissue_transcripts = []

for new_transcript in specific_file:
 stripped = new_transcript.replace('\n','')
 specific_tissue_transcripts.append(stripped)
 
#tpm_df = pd.DataFrame.from_dict(gene_total_tpm_dict, orient ='index')
#print(tpm_df)

normalized_gene_tpm = {}

#gene_total_tpm_dict.keys()
for normalized_genes in specific_tissue_transcripts:
 
 sum_of_all_genes = sum(gene_total_tpm_dict[normalized_genes])
 #sum_of_all_genes = 0
 #for transcripts in gene_total_tpm_dict[normalized_genes]:
  #sum_of_all_genes += float(transcripts)
 
 if sum_of_all_genes == 0: 
  #print(normalized_genes)
  pass
   
 elif sum_of_all_genes >= 1:
  adjusted = (0.00001 * 16)
 
  sum_of_all_genes = (sum_of_all_genes + adjusted)
  
  normalized_gene_tpm[normalized_genes] = []
  for tissues in gene_total_tpm_dict[normalized_genes]: 
   normalized_tpm = (tissues+0.00001)/sum_of_all_genes
   normalized_gene_tpm[normalized_genes].append(normalized_tpm)

#print(normalized_gene_tpm['ENSG00000000005.5'])
extreme_tpm_comparison = {'adipose':[1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],'adrenal':[0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
'brain':[0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0],'breast':[0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0],'colon':[0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0],
'heart':[0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0],'kidney':[0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0],'leukocyte':[0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0],
'liver':[0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0],'lung':[0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0],'lymph':[0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0],
'ovary':[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0],'prostate':[0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0],'skeletal':[0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0],
'testis':[0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0],'thyroid':[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1],'uniform':[1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16]}
   
   
'''''adipose':[1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],adrenal':[0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
'brain':[0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0],'breast':[0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0],'colon':[0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0],
'heart':[0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0],'kidney':[0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0],'leukocyte':[0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0],
'liver':[0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0],'lung':[0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0],'lymph':[0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0],
'ovary':[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0],'prostate':[0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0],'skeletal':[0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0],
'testis':[0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0],'thyroid':[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1], 
'uniform':[1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16,1/16]'''
 
   

kl_dictionary = {}


#test_genes = list(normalized_gene_tpm.keys())
#first_test_gene = test_genes[0]

#print(normalized_gene_tpm['ENSG00000006659.8'])
#kl_counter = 0

for kl_genes in normalized_gene_tpm.keys():
 for comparison in extreme_tpm_comparison.keys(): 
  extreme = extreme_tpm_comparison[comparison]
  original = normalized_gene_tpm[kl_genes]
  #print(kl_genes)
  #print(extreme)
  #print(original)
  
  results = sum(rel_entr(extreme,original))
 
  if kl_genes not in kl_dictionary.keys():
   kl_dictionary[kl_genes] = [results]
  
  else:
   kl_dictionary[kl_genes].append(results)
   
  #if results == float('inf'):
    #kl_counter += 1


     
#print(kl_dictionary['ENSG00000000005.5']) 
#print(gene_total_tpm_dict[first_test_gene])
#print(sum(gene_total_tpm_dict[first_test_gene]))
#print(first_test_gene)
#print(normalized_gene_tpm[first_test_gene])
  
#print(kl_dictionary)

#unorganized_values = list(kl_dictionary.values())
#unorganized_values.sort()
#print(kl_dictionary['ENSG00000000003.10'][1])

#kl_dictionary['ENSG00000000003.10'][0] = 0
#print(kl_dictionary['ENSG00000152592.9'])


kl_df = pd.DataFrame.from_dict(kl_dictionary, orient ='index')
#print(kl_df)

sorted_kl_dict = {}

max_50_list = []
#sorted_kl = list(kl_df[0])
#print(sorted_kl[0:20])
'''for tissue in range(0,len(extreme_tpm_comparison.keys())):
 sorted_kl = sorted(list(kl_df[tissue]))
 top_50 = sorted_kl[0:50]
 max_50 = max(top_50)
 max_50_list.append(max_50)
 #print(top_50)
 #hn = sorted_kl[-1]
 
 for top in top_50:
  for top_gene in kl_dictionary.keys():
   if kl_dictionary[top_gene][tissue] == top:
    sorted_kl_dict[top_gene] = kl_dictionary[top_gene]'''
    
    
   
#print(sorted_kl_dict)
#for extreme in range(0,250):
 #print(sorted_kl_dict[sorted_keys[extreme]])
#sort_df = pd.DataFrame.from_dict(sorted_kl_dict, orient ='index')
#print(sort_df)

'''outfile2 = open('transcript_total_tpm_greater_1.txt','w')

outfile2.write('Gene')
outfile2.write('\t')
for tissue in extreme_tpm_comparison.keys():
 outfile2.write(str(tissue))
 outfile2.write('\t')
outfile2.write('\n')

for kl_results in gene_total_tpm_dict.keys():
 outfile2.write(str(kl_results))
 outfile2.write('\t')
 for specific in gene_total_tpm_dict[kl_results]:
  outfile2.write(str(specific))  
  outfile2.write('\t')
 outfile2.write('\n') 
  
outfile2.close()

outfile3 = open('transcript_normalized_tpm_greater_1.txt','w')

outfile3.write('Gene')
outfile3.write('\t')
for tissue in extreme_tpm_comparison.keys():
 outfile3.write(str(tissue))
 outfile3.write('\t')
outfile3.write('\n')

for kl_results in normalized_gene_tpm.keys():
 outfile3.write(str(kl_results))
 outfile3.write('\t')
 for specific in normalized_gene_tpm[kl_results]:
  outfile3.write(str(specific))  
  outfile3.write('\t')
 outfile3.write('\n') 
  
outfile3.close()'''


'''heatmap = open('kl_heatmap_top_50.txt','w')

heatmap.write(str('Gene'))
heatmap.write('\t')
for type_tis in extreme_tpm_comparison.keys():
 heatmap.write(str(type_tis))
 heatmap.write('\t')
heatmap.write('\n')

for finalized in sorted_kl_dict.keys():
 heatmap.write(str(finalized))
 heatmap.write('\t')
 for divergence in sorted_kl_dict[finalized]:
  heatmap.write(str(divergence))
  heatmap.write('\t') 
 heatmap.write('\n')
 
heatmap.close() '''
  
outfile = open('ubiquitous_kl_transcript_results_w_uni_greater_1.txt','w')

#print(len(kl_dictionary.keys()))
#print(kl_counter)

outfile.write('Gene')
outfile.write('\t')
for tissue in extreme_tpm_comparison.keys():
 outfile.write(str(tissue))
 outfile.write('\t')
outfile.write('\n')

for kl_results in kl_dictionary.keys():
 outfile.write(str(kl_results))
 outfile.write('\t')
 for specific in kl_dictionary[kl_results]:
  outfile.write(str(specific))  
  outfile.write('\t')
 outfile.write('\n') 
  
outfile.close()

'''max_tissue = list(extreme_tpm_comparison.keys())
maxfile = open('kl_max.txt','w')
for i in range(0,len(max_50_list)):
 maxfile.write(str(max_tissue[i]))
 maxfile.write('\t')
 maxfile.write(str(max_50_list[i]))
 maxfile.write('\n')
 
maxfile.close() '''
