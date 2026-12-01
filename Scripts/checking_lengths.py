file1 = open('Transcript_id_start_cds_len.txt','r')
 
accession = []
length = []

for pd in file1:
 if 'ENST' in pd:
  t_id = pd.strip().split('\t')
  
  accession.append(t_id[0])
  length.append(int(t_id[2]))
  
orf_occur = dict(zip(accession,length)) 
###################################################################

file2 = open('current_enst.txt','r')
outfile = open('wrong_lengths.txt','w') 
current = []

for nm in file2:
 if 'ENST' in nm:
  n_id = nm.strip()
  
  current.append(n_id)
  
  
for i in range(0,len(current)):
 if current[i] in accession:
  if orf_occur[current[i]]%3 != 0:
   outfile.write(str(current[i]))
   outfile.write('\t')
   outfile.write(str(orf_occur[current[i]]))
   outfile.write('\n')
   
outfile.close()