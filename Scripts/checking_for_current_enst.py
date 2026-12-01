file1 = open('Transcript_id_start_cds_len.txt','r')
 
accession = []


for pd in file1:
 if 'ENST' in pd:
  t_id = pd.strip().split('\t')
  
  accession.append(t_id[0])
  
###################################################################

file2 = open('breast_paired_transcript_occurrences.txt','r')
outfile = open('current_enst(breast).txt','w') 
current = []

for nm in file2:
 if 'ENST' in nm:
  n_id = nm.strip()
  
  current.append(n_id[0])
  
  
for i in range(0,len(current)):
 if current[i] in accession:
   outfile.write(str(current[i]))
   outfile.write('\n')
   
outfile.close()