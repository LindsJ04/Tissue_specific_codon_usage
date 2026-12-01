#You can use this for BED files or to just create other files that require things from the main overall file with information. 

def creating_gc_tpm_dict(file_name,out_dictionary,stop_codon): #Please write stop_codon in 'TGA' format.
 for st in file_name:
  if 'ENST' in st:
   transcript = st.strip().split('\t')
   gc = float(transcript[1])
   #print(transcript)
   if stop_codon == 'TGA':
    out_dictionary[transcript[0]] = [gc,0,0]
    out_dictionary[transcript[0]].append(transcripts_and_tpm[transcript[0]])
   
   elif stop_codon == 'TAG':
    out_dictionary[transcript[0]] = [0,gc,0]
    out_dictionary[transcript[0]].append(transcripts_and_tpm[transcript[0]])
    
   elif stop_codon == 'TAA':
    out_dictionary[transcript[0]] = [0,0,gc]
    out_dictionary[transcript[0]].append(transcripts_and_tpm[transcript[0]])

#Using this function should take all three stop codons and be able to make a table from the TPMs and GC% content which will allow for any plots to extract this data easier. 
###########################################################################################
original = open('./RSEM/isoform/heart_paired_end_quals.isoforms.results','r')

transcripts_and_tpm = {}

for pd in original: 
   if 'ENST' in pd:
    t_id = pd.strip().split('\t')
    transcripts_and_tpm[t_id[0]] = float(t_id[5]) #with this we are creating the dictionary that has transcripts as keys and tpm as values
 
transcript_gc_tpm = {}
    
specific_transcripts_tga = open('gc_content_with_extra_bp_heart_tga.txt','r')
specific_transcripts_tag = open('gc_content_with_extra_bp_heart_tag.txt','r')
specific_transcripts_taa = open('gc_content_with_extra_bp_heart_taa.txt','r')

creating_gc_tpm_dict(specific_transcripts_tga,transcript_gc_tpm,'TGA')
creating_gc_tpm_dict(specific_transcripts_tag,transcript_gc_tpm,'TAG')
creating_gc_tpm_dict(specific_transcripts_taa,transcript_gc_tpm,'TAA')
  
  
#print(transcript_gc_tpm)
outfile = open('gc_tpm_heart_content.txt','w')

outfile.write('Transcripts')
outfile.write('\t')
outfile.write('TGA')
outfile.write('\t')
outfile.write('TAG')
outfile.write('\t')
outfile.write('TAA')
outfile.write('\t')
outfile.write('TPM')
outfile.write('\n')


for info in transcript_gc_tpm.keys():
 outfile.write(str(info))
 outfile.write('\t')
 outfile.write(str(transcript_gc_tpm[info][0]))
 outfile.write('\t')
 outfile.write(str(transcript_gc_tpm[info][1]))
 outfile.write('\t')
 outfile.write(str(transcript_gc_tpm[info][2]))
 outfile.write('\t')
 outfile.write(str(transcript_gc_tpm[info][3]))
 outfile.write('\n')
 
outfile.close() 
####################################################################################


