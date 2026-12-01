file1 = open('./RSEM/isoform/thyroid_paired_end_quals.isoforms.results','r')

iso_trans_id = []

iso_trans_occurr = []

iso_trans_gene = {}

for pd in file1:
 if 'ENST' in pd:
  t_id = pd.strip().split('\t')
  
  iso_trans_id.append(t_id[0])
  iso_trans_occurr.append(float(t_id[5]))
  
  iso_trans_gene[t_id[0]] = t_id[1]
  
iso_occurr_dict = {}

for nearest in range(len(iso_trans_id)):
    iso_occurr_dict[iso_trans_id[nearest]] = round(iso_trans_occurr[nearest])

outfile = open('thyroid_paired_transcript_occurrences_and_genes.txt','w')
outfile.write('-')
outfile.write('\t')
outfile.write('-')
outfile.write('\n')

for iso in iso_occurr_dict.keys():
    outfile.write(str(iso))
    outfile.write('\t')
    outfile.write(str(iso_trans_gene[iso]))
    outfile.write('\t')
    outfile.write(str(iso_occurr_dict[iso]))
    outfile.write('\n')
    
outfile.close()