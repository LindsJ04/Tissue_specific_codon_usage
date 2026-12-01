file1 = open('./RSEM/isoform/heart_paired_end_quals.isoforms.results','r')

file2 = open('own_pd_Found_transcript_and_cds_seq.txt','r')
  
file1_transcripts = []
file1_total_transcripts_occur = 0
file1_tga_transcripts_occur = 0
file1_taa_transcripts_occur = 0
file1_tag_transcripts_occur = 0
file1_random_ends = 0
file1_transcript_TPM = {}
transcript_seq = {}
file1_transcripts_tga_end = []
file1_transcripts_taa_end = []
file1_transcripts_tag_end = []
file1_random_ends_transcripts = []
file1_only_transcripts = []

all_file1_transcripts = []
all_file1_transcripts_TPM = {}

both_files_transcripts = []
file1_both_total_transcripts_occur = 0
file1_both_tga_transcripts_occur = 0
file1_both_taa_transcripts_occur = 0
file1_both_tag_transcripts_occur = 0

both_only_transcripts = []

#These are checked to be in the usable sequences %3 = 0
usable_all_file1_transcripts = []
usable_all_file1_TPM = {}
usable_file1_transcripts = []
usable_file1_TPM = {}

for pd in file1:
  if 'ENST' in pd:
   t_id = pd.strip().split('\t')
   
   all_file1_transcripts.append(t_id[0])
    
   all_file1_transcripts_TPM[t_id[0]] = float(t_id[5])
   
   if float(t_id[5]) >= 20:
    file1_transcripts.append(t_id[0])
    #file1_total_transcripts_occur += float(t_id[5])
    file1_transcript_TPM[t_id[0]] = float(t_id[5])
    #print(total_transcripts_number)
      
       

for stops in file2:
  seqs = stops.strip().split('\t')
 
  if len(seqs[1])%3 == 0:
   transcript_seq[seqs[0]] = []
   for i in range(0,len(seqs[1]),3):
    codon_val = seqs[1][i:i+3]
    transcript_seq[seqs[0]].append(codon_val)
  
#All transcripts from file 1 in the transcript sequences  
for all_transcripts in all_file1_transcripts:
 if all_transcripts in transcript_seq.keys():
  usable_all_file1_transcripts.append(all_transcripts)
  usable_all_file1_TPM[all_transcripts] = all_file1_transcripts_TPM[all_transcripts]
  
#All transcripts that are >= 1 of TPM
for TPM1_transcripts in file1_transcripts:
 if TPM1_transcripts in transcript_seq.keys():
  usable_file1_transcripts.append(TPM1_transcripts)
  usable_file1_TPM[TPM1_transcripts] = file1_transcript_TPM[TPM1_transcripts]

'''for ends in file1_transcripts:
  if ends in transcript_seq.keys():
   if transcript_seq[ends][-1] == 'TGA':
    #file1_tga_transcripts_occur += file1_transcript_TPM[ends]
    file1_transcripts_tga_end.append(ends) 
    
   elif transcript_seq[ends][-1] == 'TAA':  
    file1_transcripts_taa_end.append(ends)

   elif transcript_seq[ends][-1] == 'TAG':  
    file1_transcripts_tag_end.append(ends)'''
    
#print(file1_total_transcripts_occur)
#print(file1_tga_transcripts_occur)       

#print(file1_freq)
##########################################################
file3 = open('./RSEM/isoform/lung_paired_end_quals.isoforms.results','r')

file3_transcripts = []
file3_total_transcripts_occur = 0
file3_tga_transcripts_occur = 0
file3_taa_transcripts_occur = 0
file3_tag_transcripts_occur = 0
file3_transcript_TPM = {}
file3_transcripts_tga_end = []
file3_transcripts_taa_end = []
file3_transcripts_tag_end = []
file3_only_transcripts = []

usable_file3_transcripts = []
usable_file3_TPM = {}

file3_both_total_transcripts_occur = 0
file3_both_tga_transcripts_occur = 0
file3_both_taa_transcripts_occur = 0
file3_both_tag_transcripts_occur = 0

for script in file3:
  if 'ENST' in script:
   t3_id = script.strip().split('\t')
  
   if float(t3_id[5]) >= 20:
    file3_transcripts.append(t3_id[0])
    #file3_total_transcripts_occur += float(t3_id[5])
    file3_transcript_TPM[t3_id[0]] = float(t3_id[5])
    #print(t3_id[0]) works

for TPM3_transcripts in file3_transcripts:
 if TPM3_transcripts in transcript_seq.keys():
  usable_file3_transcripts.append(TPM3_transcripts)
  usable_file3_TPM[TPM3_transcripts] = file3_transcript_TPM[TPM3_transcripts]

#print(file3_transcripts)    

#print(file3_transcripts_tga_end)    

#print(sum(file1_transcript_TPM.values()))
#print(sum(file3_transcript_TPM.values()))

#print(file3_total_transcripts_occur)
#print(file3_tga_transcripts_occur)


for hearts in usable_file1_transcripts:
 if hearts in usable_file3_transcripts:
  both_files_transcripts.append(hearts)
  
 else:
  file1_only_transcripts.append(hearts)


#File 1 only transcripts
#This has been checked and the frequencies are correct.
for ends in file1_only_transcripts:
  if ends in transcript_seq.keys():
   file1_total_transcripts_occur += float(file1_transcript_TPM[ends])
   if transcript_seq[ends][-1] == 'TGA':
    file1_tga_transcripts_occur += file1_transcript_TPM[ends]
    #file1_transcripts_tga_end.append(ends) 
    
   elif transcript_seq[ends][-1] == 'TAA':  
    file1_taa_transcripts_occur += file1_transcript_TPM[ends]
    #file1_transcripts_taa_end.append(ends)

   elif transcript_seq[ends][-1] == 'TAG':  
    file1_tag_transcripts_occur += file1_transcript_TPM[ends]
    #file1_transcripts_tag_end.append(ends)
    
   else:
    file1_random_ends += file1_transcript_TPM[ends]
    file1_random_ends_transcripts.append(ends)
      
#for file1_only in file1_only_transcripts:
 #file1_total_transcripts_occur += float(file1_transcript_TPM[file1_only])  

'''for tga_end in file1_transcripts_tga_end:
 if tga_end in file1_only_transcripts:
   file1_tga_transcripts_occur += file1_transcript_TPM[tga_end]

for taa_end in file1_transcripts_taa_end:
 if taa_end in file1_only_transcripts:
   file1_taa_transcripts_occur += file1_transcript_TPM[taa_end]
   
for tag_end in file1_transcripts_tag_end:
 if tag_end in file1_only_transcripts:
   file1_tag_transcripts_occur += file1_transcript_TPM[tag_end]''' 
 
   
#print(file1_only_transcripts)  
for lungs in usable_file3_transcripts:
 if lungs in usable_file1_transcripts:
  if lungs in both_files_transcripts:
   continue
  elif lungs not in both_files_transcripts:
   both_files_transcripts.append(lungs)
 
 else: 
  file3_only_transcripts.append(lungs)
  
  
for stops in file3_only_transcripts:   
 if stops in transcript_seq.keys():
   file3_total_transcripts_occur += float(file3_transcript_TPM[stops])
   if transcript_seq[stops][-1] == 'TGA':
    #print(stops)
    file3_tga_transcripts_occur += file3_transcript_TPM[stops]
    #file3_transcripts_tga_end.append(stops) 

   elif transcript_seq[stops][-1] == 'TAA':  
    file3_taa_transcripts_occur += file3_transcript_TPM[stops]
    #file3_transcripts_taa_end.append(stops)

   elif transcript_seq[stops][-1] == 'TAG': 
    file3_tag_transcripts_occur += file3_transcript_TPM[stops] 
    #file3_transcripts_tag_end.append(stops) 


#Shared transcripts 
for shared in both_files_transcripts:
  if shared in transcript_seq.keys():
   file1_both_total_transcripts_occur += float(usable_file1_TPM[shared])
   file3_both_total_transcripts_occur += float(usable_file3_TPM[shared])
   
   if transcript_seq[shared][-1] == 'TGA':
    file1_both_tga_transcripts_occur += usable_file1_TPM[shared]
    file3_both_tga_transcripts_occur += usable_file3_TPM[shared]
         
   elif transcript_seq[shared][-1] == 'TAA':  
    file1_both_taa_transcripts_occur += usable_file1_TPM[shared]
    file3_both_taa_transcripts_occur += usable_file3_TPM[shared]    

   elif transcript_seq[shared][-1] == 'TAG':  
    file1_both_tag_transcripts_occur += usable_file1_TPM[shared]
    file3_both_tag_transcripts_occur += usable_file3_TPM[shared]    
    
  
##########################################
#These have been checked and are good to go. 
file1_all_tga = 0
file1_all_tag = 0
file1_all_taa = 0
file1_all_extra = 0

for all in usable_all_file1_transcripts:
 if all in transcript_seq.keys():
  if transcript_seq[all][-1] == 'TGA':
   file1_all_tga += usable_all_file1_TPM[all]
  
  elif transcript_seq[all][-1] == 'TAG':
   file1_all_tag += usable_all_file1_TPM[all]

  elif transcript_seq[all][-1] == 'TAA':
   file1_all_taa += usable_all_file1_TPM[all]
   
  else:
   file1_all_extra += usable_all_file1_TPM[all]

#file1_all_ends = (file1_all_tga + file1_all_tag + file1_all_taa) 
file1_all_ends = sum(usable_all_file1_TPM.values())
#############################################
   
file3_freq = file3_tga_transcripts_occur/file3_total_transcripts_occur
file3_freq_taa = file3_taa_transcripts_occur/file3_total_transcripts_occur
file3_freq_tag = file3_tag_transcripts_occur/file3_total_transcripts_occur

file1_freq = file1_tga_transcripts_occur/file1_total_transcripts_occur
file1_freq_taa = file1_taa_transcripts_occur/file1_total_transcripts_occur
file1_freq_tag = file1_tag_transcripts_occur/file1_total_transcripts_occur
#file1_freq_random = file1_random_ends/file1_total_transcripts_occur

file1_both_freq = file1_both_tga_transcripts_occur/file1_both_total_transcripts_occur
file1_both_freq_taa = file1_both_taa_transcripts_occur/file1_both_total_transcripts_occur
file1_both_freq_tag = file1_both_tag_transcripts_occur/file1_both_total_transcripts_occur

file3_both_freq = file3_both_tga_transcripts_occur/file3_both_total_transcripts_occur
file3_both_freq_taa = file3_both_taa_transcripts_occur/file3_both_total_transcripts_occur
file3_both_freq_tag = file3_both_tag_transcripts_occur/file3_both_total_transcripts_occur

#file1_tga_whole = file1_all_tga/file1_all_ends
#file1_tag_whole = file1_all_tag/file1_all_ends
#file1_taa_whole = file1_all_taa/file1_all_ends
#file1_extra_whole = file1_all_extra/file1_all_ends

#print(file1_freq)
#print(file1_freq_taa)
#print(file1_freq_tag)
#print(file1_extra_whole)
#print(file1_freq_taa)
#print(file1_freq_tag)

#print(file3_only_transcripts)  
outfile1 = open('transcripts_separated_heart_lung_tpm_20.txt','w')

outfile1.write(str('TPM is >='))
outfile1.write('\t')
outfile1.write(str('20'))
outfile1.write('\n')
outfile1.write('Transcript Frequency:')
outfile1.write('\t')
outfile1.write('Heart Only')
outfile1.write('\t')
outfile1.write('Lung Only')
outfile1.write('\n')
outfile1.write('TGA')
outfile1.write('\t')
outfile1.write(str(file1_freq))
outfile1.write('\t')
outfile1.write(str(file3_freq))
outfile1.write('\n')
outfile1.write('TAA')
outfile1.write('\t')
outfile1.write(str(file1_freq_taa))
outfile1.write('\t')
outfile1.write(str(file3_freq_taa))
outfile1.write('\n')
outfile1.write('TAG')
outfile1.write('\t')
outfile1.write(str(file1_freq_tag))
outfile1.write('\t')
outfile1.write(str(file3_freq_tag))
outfile1.write('\n')
outfile1.write('\n')

'''outfile1.write('Lung Only Transcript Frequency:')
outfile1.write('\n')
outfile1.write('TGA')

outfile1.write('\n')
outfile1.write('TAA')
outfile1.write('\t')
outfile1.write(str(file3_freq_taa))
outfile1.write('\n')
outfile1.write('TAG')
outfile1.write('\t')
outfile1.write(str(file3_freq_tag))
outfile1.write('\n')
outfile1.write('\n')'''

outfile1.write('Shared Transcript Frequency:')
outfile1.write('\t')
outfile1.write('Heart Shared')
outfile1.write('\t')
outfile1.write('Lung Shared')
outfile1.write('\n')
outfile1.write('TGA')
outfile1.write('\t')
outfile1.write(str(file1_both_freq))
outfile1.write('\t')
outfile1.write(str(file3_both_freq))
outfile1.write('\n')
outfile1.write('TAA')
outfile1.write('\t')
outfile1.write(str(file1_both_freq_taa))
outfile1.write('\t')
outfile1.write(str(file3_both_freq_taa))
outfile1.write('\n')
outfile1.write('TAG')
outfile1.write('\t')
outfile1.write(str(file1_both_freq_tag))
outfile1.write('\t')
outfile1.write(str(file3_both_freq_tag))
outfile1.write('\n')
outfile1.write('\n')

outfile1.write('Heart Only Transcripts:')
outfile1.write('\n')

for first in file1_only_transcripts:
 outfile1.write(str(first))
 outfile1.write('\t')
 outfile1.write(str(file1_transcript_TPM[first]))
 outfile1.write('\n')
 
outfile1.write('\n')

outfile1.write('Lung Only Transcript:')
outfile1.write('\n')

for second in file3_only_transcripts:
 outfile1.write(str(second))
 outfile1.write('\t')
 outfile1.write(str(file3_transcript_TPM[second]))
 outfile1.write('\n')
 
outfile1.write('\n')
outfile1.write('Transcripts in Both:')
outfile1.write('\n')
for both in both_files_transcripts:
 outfile1.write(str(both))
 outfile1.write('\t')
 outfile1.write(str(file1_transcript_TPM[both]))
 outfile1.write('\t')
 outfile1.write(str(file3_transcript_TPM[both]))
 outfile1.write('\n')  
 
outfile1.close()

outfile2 = open('shared_transcripts_heart_lung_tpm_20.txt','w')

for kld in both_files_transcripts:
 outfile2.write(str(kld))
 outfile2.write('\t')
 outfile2.write(str(usable_file1_TPM[kld]))
 outfile2.write('\t')
 outfile2.write(str(usable_file3_TPM[kld]))
 outfile2.write('\n')  
 
outfile2.close()
