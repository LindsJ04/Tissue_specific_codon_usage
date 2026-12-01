tpm_1 = open('transcripts_separated_heart_lung_tpm_1.txt','r')
tpm_5 = open('transcripts_separated_heart_lung_tpm_5.txt','r')
tpm_10 = open('transcripts_separated_heart_lung_tpm_10.txt','r')
tpm_15 = open('transcripts_separated_heart_lung_tpm_15.txt','r')
tpm_20 = open('transcripts_separated_heart_lung_tpm_20.txt','r')

def tpm_dict(tpm_file,first_dict):
 for freq_in_tpm in tpm_file:
  if 'TPM' in freq_in_tpm:
   tpm = freq_in_tpm.split()
   tpm_cutoff = tpm[3]
   #print(tpm)
   
  elif 'Heart Only' in freq_in_tpm:
   #print('yes')
   for line_tga in tpm_file:
    codon_and_freq_tga = line_tga.split()
    if 'TGA' in line_tga:
     #print(line_tga)
     #print(codon_and_freq_tga)  
     first_dict[(tpm_cutoff,'TGA')] = codon_and_freq_tga[1] 
     
    elif 'TAA' in line_tga:
     first_dict[(tpm_cutoff,'TAA')] = codon_and_freq_tga[1]
     
    elif 'TAG' in line_tga:
     first_dict[(tpm_cutoff,'TAG')] = codon_and_freq_tga[1] 
       
    else:
     break
   
heart_dict = {}

tpm_dict(tpm_1,heart_dict)
print(heart_dict)