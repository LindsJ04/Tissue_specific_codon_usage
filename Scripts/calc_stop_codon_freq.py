import pandas as pd

def calculating_tissue_stop_codon(original,specific_file,transcript_seq,stop_codon_dict,tissue,ub_transcript_and_tpm,cumulative,transcript_stop_codon):   
 ##############################################################################################
 #file1.columns = ['Genes', 'adipose', 'adrenal','brain', 'breast', 'colon', 'heart', 'kidney', 'leukocyte', 'liver', 'lung', 'lymph', 'ovary', 'prostate', 'skeletal', 'testis', 'thyroid']
 
 
 gene_and_tpm = {}
 tissue_transcripts_occur = 0
 specific_tga_transcripts_occur = 0
 specific_taa_transcripts_occur = 0
 specific_tag_transcripts_occur = 0
 gene_and_transcripts = {}
 transcripts_and_tpm = {}
 
 #Turning the columns into lists that we can then put together into a dictionary to make it easier to call the genes we want. 
 '''genes = file1['Genes'].to_list()
 adipose = file1['adipose'].to_list()
 adrenal = file1['adrenal'].to_list()
 brain = file1['brain'].to_list()
 breast = file1['breast'].to_list()
 colon = file1['colon'].to_list()
 heart = file1['heart'].to_list()
 kidney = file1['kidney'].to_list()
 leukocyte = file1['leukocyte'].to_list()
 liver = file1['liver'].to_list()
 lung = file1['lung'].to_list()
 lymph = file1['lymph'].to_list()
 ovary = file1['ovary'].to_list()
 prostate = file1['prostate'].to_list()
 skeletal = file1['skeletal'].to_list()
 testis = file1['testis'].to_list()
 thyroid = file1['thyroid'].to_list()
 
 for tpms in range(0,len(genes)):
  gene_and_tpm[genes[tpms]] = [float(adipose[tpms]),float(adrenal[tpms]),float(brain[tpms]),float(breast[tpms]),float(colon[tpms]),float(heart[tpms]),float(kidney[tpms]),float(leukocyte[tpms]),float(liver[tpms]),float(lung[tpms]),float(lymph[tpms]),float(ovary[tpms]),float(prostate[tpms]),float(skeletal[tpms]),float(testis[tpms]),float(thyroid[tpms])]'''
 ###################################################################################################
 for pd in original: 
   if 'ENST' in pd:
    t_id = pd.strip().split('\t')
    transcripts_and_tpm[t_id[0]] = float(t_id[5]) #with this we are creating the dictionary that has transcripts as keys and tpm as values
    
    if t_id[1] in gene_and_transcripts.keys(): #here we are creating a dictionary with the gene as the key, and the transcripts as the values in list format
     gene_and_transcripts[t_id[1]].append(t_id[0])
    
    else:
     gene_and_transcripts[t_id[1]] = [t_id[0]] 
    
    '''if t_id[0] not in ub_transcript_and_tpm.keys():
     ub_transcript_and_tpm[t_id[0]] = [float(t_id[5])]
    else:
     ub_transcript_and_tpm[t_id[0]].append(float(t_id[5])) '''
 ######################################################################################################
 specific_gene_list = []
 tga_count = 0
 tag_count = 0
 taa_count = 0
 tpm_count = 0
 
 #Extracting genes from the specific tissue file
 for genes in specific_file:
  stripped = genes.replace('\n','')
  specific_gene_list.append(stripped)
  
 #genes_keys = list(gene_and_tpm.keys())
 #first_gene = genes_keys[0]
 
 #print(gene_and_tpm[first_gene][0])  
 #print(specific_gene_list[0])
 #print(first_gene)
 
 #Counting the different stops for each sequence
 for ends in specific_gene_list:
 
   if ends in ub_transcript_and_tpm.keys():
    ub_transcript_and_tpm[ends].append(transcripts_and_tpm[ends])
   else:
    ub_transcript_and_tpm[ends] = [transcripts_and_tpm[ends]]
    
  #for transcripts in gene_and_transcripts[ends]:
   if ends in transcript_seq.keys():
    #print('yes')
    #transcripts_and_tpm[transcripts]
    #transcripts_and_tpm[ends]
    tissue_transcripts_occur += transcripts_and_tpm[ends]
    tpm_count += transcripts_and_tpm[ends]
    if transcript_seq[ends][-1] == 'TGA':
     specific_tga_transcripts_occur += transcripts_and_tpm[ends]
     
     tga_count += transcripts_and_tpm[ends]
     transcript_stop_codon[ends] = [1,0,0]
     #file1_transcripts_tga_end.append(ends) 
     
    elif transcript_seq[ends][-1] == 'TAA':  
     specific_taa_transcripts_occur += transcripts_and_tpm[ends]
     
     taa_count += transcripts_and_tpm[ends]
     transcript_stop_codon[ends] = [0,1,0]
     #file1_transcripts_taa_end.append(ends)
 
    elif transcript_seq[ends][-1] == 'TAG':  
     specific_tag_transcripts_occur += transcripts_and_tpm[ends]
     
     tag_count += transcripts_and_tpm[ends]
     transcript_stop_codon[ends] = [0,0,1]
     #file1_transcripts_tag_end.append(ends)
 
    tga_freq = tga_count/tpm_count
    cumulative['TGA'].append(tga_freq)
 
    taa_freq = taa_count/tpm_count
    cumulative['TAA'].append(taa_freq)
    
    tag_freq = tag_count/tpm_count
    cumulative['TAG'].append(tag_freq)
    
 if tissue_transcripts_occur == 0:
  stop_codon_dict[tissue] = [0,0,0]
 
 else: 
  specific_tga = specific_tga_transcripts_occur/tissue_transcripts_occur
  specific_taa = specific_taa_transcripts_occur/tissue_transcripts_occur
  specific_tag = specific_tag_transcripts_occur/tissue_transcripts_occur
  
  stop_codon_dict[tissue] = [specific_tga,specific_taa,specific_tag]
 

########################################################################################################################################## 
adipose_original = open('./RSEM/isoform/adipose_paired_end_quals.isoforms.results','r')
adrenal_original = open('./RSEM/isoform/adrenal_paired_end_quals.isoforms.results','r')
brain_original = open('./RSEM/isoform/brain_paired_end_quals.isoforms.results','r')
breast_original = open('./RSEM/isoform/breast_paired_end_quals.isoforms.results','r')
colon_original = open('./RSEM/isoform/colon_paired_end_quals.isoforms.results','r')
heart_original = open('./RSEM/isoform/heart_paired_end_quals.isoforms.results','r')
kidney_original = open('./RSEM/isoform/kidney_paired_end_quals.isoforms.results','r')
leukocyte_original = open('./RSEM/isoform/leukocyte_paired_end_quals.isoforms.results','r')
liver_original = open('./RSEM/isoform/liver_paired_end_quals.isoforms.results','r')
lung_original = open('./RSEM/isoform/lung_paired_end_quals.isoforms.results','r')
lymph_original = open('./RSEM/isoform/lymph_node_paired_end_quals.isoforms.results','r')
ovary_original = open('./RSEM/isoform/overy_paired_end_quals.isoforms.results','r')
prostate_original = open('./RSEM/isoform/prostate_paired_end_quals.isoforms.results','r')
skeletal_original = open('./RSEM/isoform/skeletal_muscle_paired_end_quals.isoforms.results','r')
testis_original = open('./RSEM/isoform/testis_paired_end_quals.isoforms.results','r')
thyroid_original = open('./RSEM/isoform/thyroid_paired_end_quals.isoforms.results','r')

#file1 = pd.read_csv('gene_total_tpm.txt', sep='\s{1,}')

file2 = open('own_pd_Found_transcript_and_cds_seq.txt','r')

'''adipose_specific = open('adipose_new_specific_genes.txt','r')
adrenal_specific = open('adrenal_new_specific_genes.txt','r')
brain_specific = open('brain_new_specific_genes.txt','r')
breast_specific = open('breast_new_specific_genes.txt','r')
colon_specific = open('colon_new_specific_genes.txt','r')
heart_specific = open('heart_new_specific_genes.txt','r')
kidney_specific = open('kidney_new_specific_genes.txt','r')
leukocyte_specific = open('leukocyte_new_specific_genes.txt','r')
liver_specific = open('liver_new_specific_genes.txt','r')
lung_specific = open('lung_new_specific_genes.txt','r')
lymph_specific = open('lymph_new_specific_genes.txt','r')
ovary_specific = open('ovary_new_specific_genes.txt','r')
prostate_specific = open('prostate_new_specific_genes.txt','r')
skeletal_specific = open('skeletal_new_specific_genes.txt','r')
testis_specific = open('testis_new_specific_genes.txt','r')
thyroid_specific = open('thyroid_new_specific_genes.txt','r')'''

'''adipose_specific = open('uniform_new_specific_genes.txt','r')
adrenal_specific = open('uniform_new_specific_genes.txt','r')
brain_specific = open('uniform_new_specific_genes.txt','r')
breast_specific = open('uniform_new_specific_genes.txt','r')
colon_specific = open('uniform_new_specific_genes.txt','r')
heart_specific = open('uniform_new_specific_genes.txt','r')
kidney_specific = open('uniform_new_specific_genes.txt','r')
leukocyte_specific = open('uniform_new_specific_genes.txt','r')
liver_specific = open('uniform_new_specific_genes.txt','r')
lung_specific = open('uniform_new_specific_genes.txt','r')
lymph_specific = open('uniform_new_specific_genes.txt','r')
ovary_specific = open('uniform_new_specific_genes.txt','r')
prostate_specific = open('uniform_new_specific_genes.txt','r')
skeletal_specific = open('uniform_new_specific_genes.txt','r')
testis_specific = open('uniform_new_specific_genes.txt','r')
thyroid_specific = open('uniform_new_specific_genes.txt','r')'''

#adipose_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#adrenal_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#brain_specific = open('brain_tissue_transcripts_greater_than_1_tpm.txt','r')
#breast_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#colon_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
heart_specific = open('heart_tissue_transcripts_greater_than_1_tpm.txt','r')
#kidney_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#leukocyte_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#liver_specific = open('liver_tissue_transcripts_greater_than_1_tpm.txt','r')
#lung_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#lymph_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#ovary_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#prostate_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#skeletal_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#testis_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')
#thyroid_specific = open('thyroid_tissue_transcripts_greater_than_1_tpm.txt','r')

'''adipose_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
adrenal_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
brain_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
breast_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
colon_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
heart_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
kidney_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
leukocyte_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
liver_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
lung_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
lymph_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
ovary_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
prostate_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
skeletal_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
testis_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')
thyroid_specific = open('ubiquitous_tissue_transcripts_greater_than_1_tpm.txt','r')'''

#ubiquitous = open('uniform_new_specific_genes.txt','r')

ub_transcript_and_tpm_dict = {}

transcript_seq = {}
for stops in file2:
   seqs = stops.strip().split('\t')
  
   if len(seqs[1])%3 == 0:
    transcript_seq[seqs[0]] = []
    for i in range(0,len(seqs[1]),3):
     codon_val = seqs[1][i:i+3]
     transcript_seq[seqs[0]].append(codon_val) 
 
stop_codon_freq = {}
cumulative_dict = {'TGA':[],'TAG':[],'TAA':[],}

transcript_stop_codon_dict = {}

#calculating_tissue_stop_codon(adipose_original,adipose_specific,transcript_seq,stop_codon_freq,'adipose',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(adrenal_original,adrenal_specific,transcript_seq,stop_codon_freq,'adrenal',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(brain_original,brain_specific,transcript_seq,stop_codon_freq,'brain',ub_transcript_and_tpm_dict,cumulative_dict,transcript_stop_codon_dict)
#calculating_tissue_stop_codon(breast_original,breast_specific,transcript_seq,stop_codon_freq,'breast',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(colon_original,colon_specific,transcript_seq,stop_codon_freq,'colon',ub_transcript_and_tpm_dict)
calculating_tissue_stop_codon(heart_original,heart_specific,transcript_seq,stop_codon_freq,'heart',ub_transcript_and_tpm_dict,cumulative_dict,transcript_stop_codon_dict)
#calculating_tissue_stop_codon(kidney_original,kidney_specific,transcript_seq,stop_codon_freq,'kidney',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(leukocyte_original,leukocyte_specific,transcript_seq,stop_codon_freq,'leukocyte',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(liver_original,liver_specific,transcript_seq,stop_codon_freq,'liver',ub_transcript_and_tpm_dict,cumulative_dict,transcript_stop_codon_dict)
#calculating_tissue_stop_codon(lung_original,lung_specific,transcript_seq,stop_codon_freq,'lung',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(lymph_original,lymph_specific,transcript_seq,stop_codon_freq,'lymph',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(ovary_original,ovary_specific,transcript_seq,stop_codon_freq,'ovary',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(prostate_original,prostate_specific,transcript_seq,stop_codon_freq,'prostate',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(skeletal_original,skeletal_specific,transcript_seq,stop_codon_freq,'skeletal',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(testis_original,testis_specific,transcript_seq,stop_codon_freq,'testis',ub_transcript_and_tpm_dict)
#calculating_tissue_stop_codon(thyroid_original,thyroid_specific,transcript_seq,stop_codon_freq,'thyroid',ub_transcript_and_tpm_dict) 

#print(transcript_stop_codon_dict)
'''outfile = open('ubiquitous_tissue_transcript_stop_codon_usage_greater_than_1_tpm.txt','w')

outfile.write('Tissues')
outfile.write('\t')
outfile.write('codons')
outfile.write('\t')
outfile.write('freq')
outfile.write('\n')

for codons in stop_codon_freq.keys():
 outfile.write(str(codons))
 outfile.write('\t')
 outfile.write('TGA')
 outfile.write('\t')
 outfile.write(str(format(stop_codon_freq[codons][0], '.3f')))
 outfile.write('\n')
 outfile.write(str(codons))
 outfile.write('\t')
 outfile.write('TAA')
 outfile.write('\t')
 outfile.write(str(format(stop_codon_freq[codons][1], '.3f')))
 outfile.write('\n')
 outfile.write(str(codons))
 outfile.write('\t')
 outfile.write('TAG')
 outfile.write('\t')
 outfile.write(str(format(stop_codon_freq[codons][2], '.3f')))
 outfile.write('\n')'''

'''outfile = open('thyroid_transcript_and_tpm_great_1.txt','w')

outfile.write('Transcripts')
outfile.write('\t')
outfile.write('Adipose')
outfile.write('\t')
outfile.write('Adrenal')
outfile.write('\t')
outfile.write('Brain')
outfile.write('\t')
outfile.write('Breast')
outfile.write('\t')
outfile.write('Colon')
outfile.write('\t')
outfile.write('Heart')
outfile.write('\t')
outfile.write('Kidney')
outfile.write('\t')
outfile.write('Leukocyte')
outfile.write('\t')
outfile.write('Liver')
outfile.write('\t')
outfile.write('Lung')
outfile.write('\t')
outfile.write('Lymph')
outfile.write('\t')
outfile.write('Ovary')
outfile.write('\t')
outfile.write('Prostate')
outfile.write('\t')
outfile.write('Skeletal')
outfile.write('\t')
outfile.write('Testis')
outfile.write('\t')
outfile.write('Thyroid')
outfile.write('\t')
outfile.write('\n')

for ubiq in ub_transcript_and_tpm_dict.keys():
 outfile.write(str(ubiq))
 outfile.write('\t')
 for ubiq_tran in ub_transcript_and_tpm_dict[ubiq]:
  outfile.write(str(ubiq_tran))
  outfile.write('\t')
  
 outfile.write('\n')

outfile.close()'''

'''outfile4 = open('ub_cumulative_stop_codons.txt','w')

outfile4.write('TGA')
outfile4.write('\t')
outfile4.write('TAG')
outfile4.write('\t')
outfile4.write('TAA')
outfile4.write('\n')

for cumu in range(0,len(cumulative_dict['TGA'])):
 outfile4.write(str(cumulative_dict['TGA'][cumu]))
 outfile4.write('\t')
 outfile4.write(str(cumulative_dict['TAG'][cumu]))
 outfile4.write('\t')
 outfile4.write(str(cumulative_dict['TAA'][cumu]))
 outfile4.write('\n')

outfile4.close()'''

outfile5 = open('heart_tpm_stop_codon_info.txt','w')

outfile5.write('Transcripts')
outfile5.write('\t')
outfile5.write('TPM')
outfile5.write('\t')
outfile5.write('TGA')
outfile5.write('\t')
outfile5.write('TAA')
outfile5.write('\t')
outfile5.write('TAG')
outfile5.write('\n')

for names in transcript_stop_codon_dict.keys():
 outfile5.write(str(names))
 outfile5.write('\t')
 outfile5.write(str(ub_transcript_and_tpm_dict[names][0]))
 outfile5.write('\t')
 outfile5.write(str(transcript_stop_codon_dict[names][0]))
 outfile5.write('\t')
 outfile5.write(str(transcript_stop_codon_dict[names][1]))
 outfile5.write('\t')
 outfile5.write(str(transcript_stop_codon_dict[names][2]))
 outfile5.write('\n')
  
outfile5.close()
