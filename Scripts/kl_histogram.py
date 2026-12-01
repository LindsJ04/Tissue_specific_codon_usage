import pandas as pd
from matplotlib import pyplot as plt

#Need to connect each transcript with its respective gene, have shared transcript code written if needed
def obtain_gene_tpm_and_gene_tpm_total(tpm_file,total_tpm_dict):

 gene_transcript_dict = {}

 transcript_gene_dict = {}

 transcript_TPM_dict ={}

 #shared_gene_transcript_dict = {}
 
 for transcripts in tpm_file:
  #print(transcripts)
  if 'ENST' in transcripts: #creating the overall dictionaries that hold the genes, transcripts, and TPMS for easier access
   transcript_tpms = transcripts.split()
   #print(transcript_tpms)
   transcript_gene_dict[transcript_tpms[0]] = transcript_tpms[1]
   transcript_TPM_dict[transcript_tpms[0]] = float(transcript_tpms[5])
  
   if transcript_tpms[1] in gene_transcript_dict.keys():
    gene_transcript_dict[transcript_tpms[1]].append(transcript_tpms[0])
    
   elif transcript_tpms[1] not in gene_transcript_dict.keys():
    gene_transcript_dict[transcript_tpms[1]] = [transcript_tpms[0]]
  
   if transcript_tpms[1] in total_tpm_dict.keys():#creating the overall dictionaries that hold the genes overall tpm, should be able to use any of the files since they should all be organized the same
    pass
   
   elif transcript_tpms[1] not in total_tpm_dict.keys():
    total_tpm_dict[transcript_tpms[1]] = []
  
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

def only_obtain_gene_tpm(tpm_file,total_tpm_dict):

 gene_transcript_dict = {}

 transcript_gene_dict = {}

 transcript_TPM_dict ={}

 #shared_gene_transcript_dict = {}
 
 for transcripts in tpm_file:
  #print(transcripts)
  if 'ENST' in transcripts: #creating the overall dictionaries that hold the genes, transcripts, and TPMS for easier access
   transcript_tpms = transcripts.split()
   #print(transcript_tpms)
   transcript_gene_dict[transcript_tpms[0]] = transcript_tpms[1]
   transcript_TPM_dict[transcript_tpms[0]] = float(transcript_tpms[5])
  
   if transcript_tpms[1] in gene_transcript_dict.keys():
    gene_transcript_dict[transcript_tpms[1]].append(transcript_tpms[0])
    
   elif transcript_tpms[1] not in gene_transcript_dict.keys():
    gene_transcript_dict[transcript_tpms[1]] = [transcript_tpms[0]]
  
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

gene_occur_df = pd.DataFrame.from_dict(gene_total_tpm_dict, orient ='index')

freq_list = list(gene_occur_df[8]) 
print(len(freq_list))
#print(max(freq_list))
'''plt.title("Liver TPM Frequency")
  
plt.xlabel('TPM Count')
plt.ylabel('Occurrence')
#plt.xlim(0, 10000)
#bins=[1000,2000,3000,4000,5000,6000,7000,8000,9000,10000]

plt.hist(freq_list, bins=[1000,2000,3000,4000,5000,6000,7000,8000,9000,10000])
#plt.savefig('Adipose_gene_freq.png')
plt.show()'''