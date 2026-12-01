import random
genome = open('thyroid_paired_transcript_occurrences_and_genes.txt','r')

genes = {}
gene_list = []
t_ids_gene = {}
t_ids_occur = {}
random.seed(8)

for transcript in genome:
 if 'ENST' in transcript:
  t_ids = transcript.strip().split('\t')
  #can form all of this into one dictionary with two keys
  if t_ids[1] not in genes:
   genes[(t_ids[1],'t_id')] = []
   genes[(t_ids[1],'occurrences')] = []
   gene_list.append(t_ids[1])
   #genes[(t_ids[1],'t_id')].append(t_ids[0])
   #genes[(t_ids[1],'occurrences')].append(t_ids[2])
      
  t_ids_gene[t_ids[0]] = t_ids[1]
  t_ids_occur[t_ids[0]] = t_ids[2]


for transcript in t_ids_gene:
 
 genes[(t_ids_gene[transcript],'t_id')].append(transcript)
 genes[(t_ids_gene[transcript],'occurrences')].append(t_ids_occur[transcript])

shuffled_transcript_occurrences = {}
 
#You need to use random.seed() to be able to reproduce the same results and not effect the original results.  

for occurrences in gene_list:
 #print(random.shuffle(genes[('ENSG00000000003.10','occurrences')])
 occur = genes[(occurrences,'occurrences')]
 random.shuffle(occur)
 transcript_ids = genes[(occurrences,'t_id')]
 for pair in range(0,len(occur)):
  shuffled_transcript_occurrences[transcript_ids[pair]] = occur[pair]
  

        
outfile = open('thyroid_transcript_occur_shuffle(8).txt','w')

for frequency in shuffled_transcript_occurrences:
    outfile.write(str(frequency))
    outfile.write('\t')
    outfile.write(str(shuffled_transcript_occurrences[frequency]))
    outfile.write('\n')

outfile.close()        