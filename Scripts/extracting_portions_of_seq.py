file1 = open('Transcript_id_start_cds_len.txt','r')

file2 = open('./RSEM/gencode.v19.pc_transcripts.fa','r')

transcript_id_dict = {}
transcript_id_gene = {}

ids = []
start = []
length = []

for pd in file1:
 if 'ENST' in pd:
  t_id = pd.strip().split('\t')
  
  ids.append(t_id[0])
  start.append(t_id[1])
  length.append(t_id[2])

transcript_start_dict = dict(zip(ids,start))
transcript_cds_len = dict(zip(ids,length))

#flag = 0
transcript_id = ''
num_transcript = 0


for line in file2:
 #print(line)
 if '>' in line: 
  #flag = 0 
  id_line = line.strip().split('|')
  
  transcript_id = id_line[0]
  transcript_id = transcript_id.replace('>','')
  
  gene_id = id_line[1]
  
  '''if 'protein_coding' in line:
   flag += 1''' 
  transcript_id_dict[transcript_id] = ''
  transcript_id_gene[transcript_id] = gene_id
  num_transcript += 1
 
 #elif flag == 1: 
 else:  
  #for string in file:
   #for nuc in string:
   #for nuc in line:    
    #if nuc == 'A' or nuc == 'T' or nuc == 'C' or nuc == 'G':
     nuc = line.strip()
     transcript_id_dict[transcript_id] = nuc

#print("num of transcript in fa file : ", num_transcript)
   
#Now we are going to check that the transcript ids that were found in the gtf file are in the fa file. 
usable = []

original = transcript_id_dict.keys()
for found in ids:
 if found in original:
  usable.append(found)

   
transcript_and_cds = {}

for pos in usable:
    start_num = int(transcript_start_dict[pos]) - 1
    cds_length = (start_num + int(transcript_cds_len[pos]))
    upstream = (cds_length - 33)
    downstream = (cds_length + 20)
    read = transcript_id_dict[pos]
    cds = read[upstream:downstream]
    transcript_and_cds[pos] = cds

outfile = open('end_portion_of_sequence.txt','w')
for es in usable:
 outfile.write(str(es))
 outfile.write('\t')
 outfile.write(str(transcript_id_gene[es]))
 outfile.write('\t')
 outfile.write(str(transcript_and_cds[es]))
 outfile.write('\n')
 
outfile.close()