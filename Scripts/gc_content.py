import operator

'''def gc_calculator(gc_dict, seq_dict,specific_transcripts_list):
 
 gc_overall = 0
 total_overall = 0  
   
 for counting in specific_transcripts_list:
  if counting in seq_dict.keys():
   #print('yes')
   total_count = 0
   gc_counter = 0
   for content in seq_dict[counting]:
     total_count = total_count + 1
     total_overall = total_overall + 1
     if content == "G" or content == "C":
       gc_counter = gc_counter + 1
       gc_overall = gc_overall + 1
   
   gc_dict[counting] = gc_counter/total_count
  #print(total_overall) 
 total_gc = gc_overall/total_overall
  #print(total_gc)
 gc_dict['overall'] = total_gc
  #return(gc_dict)
###########################################################################

def gc_calculator_specific(gc_dict, seq_dict,specific_transcripts_list):
 
 gc_overall = 0
 total_overall = 0  
 
  
 for counting in specific_transcripts_list:
  if counting in seq_dict.keys():
   #print('yes')
   total_count = 0
   gc_counter = 0
   for content in seq_dict[counting]:
     total_count = total_count + 1
     total_overall = total_overall + 1
     
     if content == "G" or content == "C":
       gc_counter = gc_counter + 1
       gc_overall = gc_overall + 1
       
   
   gc_dict[counting] = gc_counter/total_count
  #print(total_overall) 
 total_gc = gc_overall/total_overall
  #print(total_gc)
 gc_dict['overall'] = total_gc
 
#########################################################################
file1 = open('Transcript_id_start_cds_len.txt','r')

file2 = open('./RSEM/gencode.v19.pc_transcripts.fa','r')

transcript_id_dict = {}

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
  
  #if 'protein_coding' in line:
   #flag += 1
  transcript_id_dict[transcript_id] = ''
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

#print(usable) #this works
   
transcript_and_cds = {}
gc_cds = {}
gc_cds_tga = {}
gc_cds_tag = {}
gc_cds_taa = {}

for_motifs = {}
taa_motifs = {}
tag_motifs = {}
tga_motifs = {}

for pos in usable:
    #print(pos)
    start_num = int(transcript_start_dict[pos]) - 1
    cds_length = (start_num + int(transcript_cds_len[pos])) 
    read = transcript_id_dict[pos]
    cds = list(read[start_num:cds_length])
    
    seq_length = len(cds)
    
    if seq_length%3 == 0:
      transcript_and_cds[pos] = cds
    
    
    transcript_length = len(transcript_id_dict[pos])
    
    
    
    #print(first_check)
    #print(transcript_length)
    #print(transcript_end)
    #Add the 30 bp to the end of the transcript
    if transcript_length > cds_length:
      
      known_length = int(transcript_length - cds_length)
      #print(transcript_end)
      #print(extra_bp)
      if known_length <= 30:
       extra_bp = cds_length + known_length
       #print(extra_bp)
       #for extra in range(cds_length, extra_bp):
       #if read[extra] != '\n' or read[extra] != '':
       gc = list(read[cds_length-33:extra_bp])
       for_motifs[pos] = read[cds_length-33:extra_bp] 
       gc_cds[pos] = gc
       #gc_cds[pos].append(read[extra])
       stop_codon_short = gc[30:33]
       #print(stop_codon_short)
       if stop_codon_short == ['T','G','A']:
         del gc[29:32]
         gc_cds_tga[pos] = gc
         tga_motifs[pos] = gc
         #print(len(gc))
       elif stop_codon_short == ['T','A','G']:
         del gc[29:32]
         gc_cds_tag[pos] = gc
         tag_motifs[pos] = gc
         
       elif stop_codon_short == ['T','A','A']:
         del gc[29:32]
         gc_cds_taa[pos] = gc
         taa_motifs[pos] = gc
        
      elif known_length > 30:
       #print('yes')
       too_long = cds_length + 30
       #print(too_long)
       #for too_extra in range(cds_length, too_long):
         #if read[too_extra] != '\n' or read[too_extra] != '':
       extra_gc = list(read[cds_length-33:too_long])
       for_motifs[pos] = read[cds_length-33:too_long]
       gc_cds[pos] = extra_gc
       stop_codon = extra_gc[30:33]
       #print(stop_codon)
       if stop_codon == ['T','G','A']:
         del extra_gc[29:32]
         gc_cds_tga[pos] = extra_gc
         tga_motifs[pos] = extra_gc
         #print(len(extra_gc))
         
       elif stop_codon == ['T','A','G']:
         del extra_gc[29:32]
         gc_cds_tag[pos] = extra_gc
         tag_motifs[pos] = extra_gc
         #print(len(extra_gc))
       elif stop_codon == ['T','A','A']:
         del extra_gc[29:32]
         gc_cds_taa[pos] = extra_gc
         taa_motifs[pos] = extra_gc  
         
          #gc_cds[pos].append(read[too_extra])
        #else:
          #break
      
#print(gc_cds['ENST00000341676.5'])      
#print(gc_cds_taa['ENST00000373020.4'])
#print(gc_cds_tag.keys())

#print(transcript_and_cds)
#print(transcript_start_dict[ENST00000534600.1])
#print(transcript_cds_len['ENST00000578627.1'])
#print(transcript_id_dict['ENST00000578627.1']) #this works
          
#extract the tissue specific transcripts and then extract their ends sequences to use for gc content. 
tissue_specific = open('heart_tissue_transcripts_greater_than_1_tpm.txt','r')

specific_transcripts = []
for transcript in tissue_specific:
  transcript_cleaned = transcript.strip().split('\n')
  specific_transcripts.append(transcript_cleaned[0])
 
#print(specific_transcripts)
#for use in specific_transcripts:
 #if use in usable:
  #print(use)'''
   
'''gc_content = {}
gc_content_tga = {}
gc_content_tag = {}
gc_content_taa = {}


gc_calculator(gc_content, gc_cds,specific_transcripts)
gc_calculator(gc_content_tga, gc_cds_tga,specific_transcripts)
gc_calculator(gc_content_tag, gc_cds_tag,specific_transcripts)
gc_calculator(gc_content_taa, gc_cds_taa,specific_transcripts)  
     

outfile = open('gc_content_with_extra_bp_heart.txt','w')

outfile.write('Overall GC Content:')
outfile.write('\t')
outfile.write(str(gc_content['overall']))
outfile.write('\n')
for overal in gc_content.keys():
 if overal != 'overall':
  outfile.write(str(overal))
  outfile.write('\t')
  outfile.write(str(gc_content[overal]))
  outfile.write('\n')
outfile.close()

outfile1 = open('gc_content_with_extra_bp_heart_tga.txt','w')
outfile1.write('Overall TGA GC Content:')
outfile1.write('\t')
outfile1.write(str(gc_content_tga['overall']))
outfile1.write('\n')
for overall_tga in gc_content_tga.keys():
 if overall_tga != 'overall':
  outfile1.write(str(overall_tga))
  outfile1.write('\t')
  outfile1.write(str(gc_content_tga[overall_tga]))
  outfile1.write('\n') 
outfile1.close()
 
outfile2 = open('gc_content_with_extra_bp_heart_tag.txt','w')
outfile2.write('Overall TAG GC Content:')
outfile2.write('\t')
outfile2.write(str(gc_content_tag['overall']))
outfile2.write('\n') 
for overall_tag in gc_content_tag.keys():
 if overall_tag != 'overall':
  outfile2.write(str(overall_tag))
  outfile2.write('\t')
  outfile2.write(str(gc_content_tag[overall_tag]))
  outfile2.write('\n')
outfile2.close()

outfile3 = open('gc_content_with_extra_bp_heart_taa.txt','w')
outfile3.write('Overall TAA GC Content:')
outfile3.write('\t')
outfile3.write(str(gc_content_taa['overall']))
outfile3.write('\n')
for overall_taa in gc_content_taa.keys():
 if overall_taa != 'overall':
  outfile3.write(str(overall_taa))
  outfile3.write('\t')
  outfile3.write(str(gc_content_taa[overall_taa]))
  outfile3.write('\n')
outfile3.close()'''

################################################################
'''motif_file = open('end_sequence_for_motifs_tga_heart_left.fa','w')
motif_1 = open('end_sequence_for_motifs_tga_heart_right.fa','w')

for at in specific_transcripts:
 if at in tga_motifs.keys():
  motif_file.write('>')
  motif_file.write(str(at))
  motif_file.write('\n')
  motif_file.write(str(for_motifs[at][0:30]))
  motif_file.write('\n')
  motif_file.write('\n')
  motif_1.write('>')
  motif_1.write(str(at))
  motif_1.write('\n')
  motif_1.write(str(for_motifs[at][33:]))
  motif_1.write('\n')
  motif_1.write('\n')
  
motif_1.close()
motif_file.close()


motif_file2 = open('end_sequence_for_motifs_tag_heart_left.fa','w')
motif_2 = open('end_sequence_for_motifs_tag_heart_right.fa','w')

for bt in specific_transcripts:
 if bt in tag_motifs.keys():
  motif_file2.write('>')
  motif_file2.write(str(bt))
  motif_file2.write('\n')
  motif_file2.write(str(for_motifs[bt][0:30]))
  motif_file2.write('\n')
  motif_file2.write('\n')
  motif_2.write('>')
  motif_2.write(str(bt))
  motif_2.write('\n')
  motif_2.write(str(for_motifs[bt][33:]))
  motif_2.write('\n')
  motif_2.write('\n')

motif_file2.close()  
motif_2.close()


motif_file3 = open('end_sequence_for_motifs_taa_heart_left.fa','w')
motif_3 =  open('end_sequence_for_motifs_taa_heart_right.fa','w')

for ct in specific_transcripts:
 if ct in taa_motifs.keys():
  motif_file3.write('>')
  motif_file3.write(str(ct))
  motif_file3.write('\n')
  motif_file3.write(str(for_motifs[ct][0:30]))
  motif_file3.write('\n')
  motif_file3.write('\n')
  motif_3.write('>')
  motif_3.write(str(ct))
  motif_3.write('\n')
  motif_3.write(str(for_motifs[ct][33:]))
  motif_3.write('\n')
  motif_3.write('\n')

motif_file3.close()  
motif_3.close()
################################################################
#These files will be used to be shuffled, so they will be set up differently, and be easier to extract the data from the text file. 
motif_shuffle = open('end_sequence_for_motifs_tga_heart_for_shuffle.txt','w')

for dt in specific_transcripts:
 if dt in tga_motifs.keys():
  motif_shuffle.write(str(dt))
  motif_shuffle.write('\t')
  motif_shuffle.write(str(for_motifs[dt][0:30]))
  motif_shuffle.write('\t')
  motif_shuffle.write(str(for_motifs[dt][33:]))
  motif_shuffle.write('\n')
  
motif_shuffle.close()


motif_shuffle2 = open('end_sequence_for_motifs_tag_heart_for_shuffle.txt','w')

for et in specific_transcripts:
 if et in tag_motifs.keys():
  motif_shuffle2.write(str(et))
  motif_shuffle2.write('\t')
  motif_shuffle2.write(str(for_motifs[et][0:30]))
  motif_shuffle2.write('\t')
  motif_shuffle2.write(str(for_motifs[et][33:]))
  motif_shuffle2.write('\n')
  
motif_shuffle2.close()


motif_shuffle3 = open('end_sequence_for_motifs_taa_heart_for_shuffle.txt','w')

for ft in specific_transcripts:
 if ft in taa_motifs.keys():
  motif_shuffle3.write(str(ft))
  motif_shuffle3.write('\t')
  motif_shuffle3.write(str(for_motifs[ft][0:30]))
  motif_shuffle3.write('\t')
  motif_shuffle3.write(str(for_motifs[ft][33:]))
  motif_shuffle3.write('\n')
  
motif_shuffle3.close()'''




##########################################################################
#GC counter for the full end sequence of the transcripts

file1 = open('Transcript_id_start_cds_len.txt','r')

file2 = open('./RSEM/gencode.v19.pc_transcripts.fa','r')


transcript_id_dict = {}
#Finding the starting position and the length of the sequence of each transcript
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
#This is grabbing all the sequence for each ID

for line in file2:
 #print(line)
 if '>' in line: 
  flag = 0 
  id_line = line.strip().split('|')
  
  transcript_id = id_line[0]
  transcript_id = transcript_id.replace('>','')
  
  #if 'protein_coding' in line:
  flag += 1
  #transcript_id_dict[transcript_id] = ''
  #num_transcript += 1
 
 elif flag == 1: 
   
  #else:  
  #for string in file:
   #for nuc in string:
   #for nuc in line:    
    #if nuc == 'A' or nuc == 'T' or nuc == 'C' or nuc == 'G':
     #print(line)
     nuc = line.strip()
     transcript_id_dict[transcript_id] = nuc

#print(len(transcript_id_dict.keys()))
#########################################################################
 
#print("num of transcript in fa file : ", num_transcript)
   
#Now we are going to check that the transcript ids that were found in the gtf file are in the fa file. 
usable = []

original = list(transcript_id_dict.keys())
for found in ids:
 if found in original:
  usable.append(found) 
  
utr_dict_taa = {}
utr_dict_tga = {}
utr_dict_tag = {}

utr_taa_stops = 0
utr_taa_transcripts = 0

utr_tga_stops = 0
utr_tga_transcripts = 0

utr_tag_stops = 0
utr_tag_transcripts = 0

stop_c = 0

total_taa = 0
total_tga = 0
total_tag = 0

total_transcript_prob_taa = 0
total_transcript_prob_tga = 0
total_transcript_prob_tag = 0

no_utr = 0
no_stop = 0
adjusted = 0
same = 0
no_cds = 0

used = 0
stop_taa = 0
stop_tga = 0
stop_tag = 0

utr_taa_whole_seq = {}
utr_tga_whole_seq = {}
utr_tag_whole_seq = {}

#print(transcript_id_dict['ENST00000250838.4'])
#start_num = int(transcript_start_dict['ENST00000250838.4']) - 1
#cds_length = (start_num + int(transcript_cds_len['ENST00000250838.4']))
#read = transcript_id_dict['ENST00000250838.4']
#cds = read[cds_length:]
#print(start_num)
#print(cds_length)
#print(cds)

#seq_length = len(cds)

#if seq_length%3 == 0:
  #seq_length = len(cds)
  
#print(seq_length)
#print('\n')
#print(transcript_id_dict['ENST00000382287.1'])

for pos in usable:
    #print(pos)
    start_num = int(transcript_start_dict[pos]) - 1
    cds_length = (start_num + int(transcript_cds_len[pos])) # add -3 to this equation to obtain the original stop codon of the transcript, otherwise remove it to start from after the stop codon
    stop_codon = cds_length - 3
    read = transcript_id_dict[pos]
    cds = read[cds_length:] #This will gather the correct portion of the sequence
    
    seq_length = len(cds)
    
    #if len(transcript_id_dict[pos]) > 0:
      #no_cds = no_cds + 1
    
    taa_a = 0
    taa_t = 0
    taa_c = 0
    taa_g = 0
    
    tga_a = 0
    tga_t = 0
    tga_c = 0
    tga_g = 0
    
    tag_a = 0
    tag_t = 0
    tag_c = 0
    tag_g = 0
    
    local_taa = 0
    local_tga = 0
    local_tag = 0
    
    p_taa_a = 0
    p_tga_a = 0 
    p_tag_a = 0
    
    #stop_c = stop_c + 1
    
    
    if seq_length%3 != 0:
      end_part = seq_length % 3
      adjusted = adjusted + 1
      
      if end_part == 2:
        cds = cds[:-2]
      elif end_part == 1:
        cds = cds[:-1]
      
      seq_length = len(cds) 
         
    else:
      same = same + 1
      seq_length = len(cds)  
    
         
       
    if seq_length > 3000:  
     #used = used +1  
     
     cds = cds[:3000]
      
      
     #seq_length = len(cds)
     
     if read[stop_codon:cds_length] == 'TAA':
       stop_taa = stop_taa + 1
       #utr_dict_taa[pos] = [0]
       utr_taa_transcripts = utr_taa_transcripts + 1
       utr_dict_taa[pos] = []
       total_taa = total_taa + 1
       
       for nucleotide in range(0,len(cds)):
         #print(nucleotide)
         if cds[nucleotide] == 'A':
           taa_a = taa_a + 1
           
         elif cds[nucleotide] == 'T':
           taa_t = taa_t + 1
           
         elif cds[nucleotide] == 'C':
           taa_c = taa_c + 1
           
         elif cds[nucleotide] == 'G':
           taa_g = taa_g + 1  
       
       utr_taa_whole_seq[pos] = [cds, len(cds)] 
       for codon in range(0,len(cds),3):
        triplet = cds[codon:codon+3]
        #print(triplet)
        utr_dict_taa[pos].append(triplet)
        
        '''if triplet == 'TAA':
          #print(triple)
          if utr_dict_taa[pos][0] == 0:
             utr_dict_taa[pos].pop(0)
             utr_dict_taa[pos].append([triplet,codon])
          else:
             utr_dict_taa[pos].append([triplet,codon])
             utr_taa_stops = utr_taa_stops + 1
             local_taa = local_taa + 1
          
        elif triplet == 'TGA':
          #print(triple)
          if utr_dict_taa[pos][0] == 0:
             utr_dict_taa[pos].pop(0)
             utr_dict_taa[pos].append([triplet,codon])
          else:
             utr_dict_taa[pos].append([triplet,codon])
             utr_taa_stops = utr_taa_stops + 1
             local_tga = local_tga + 1
          
        elif triplet == 'TAG':
          #print(triple)
          if utr_dict_taa[pos][0] == 0:
             utr_dict_taa[pos].pop(0)
             utr_dict_taa[pos].append([triplet,codon])
          else:
             utr_dict_taa[pos].append([triplet,codon])
             utr_taa_stops = utr_taa_stops + 1
             local_tag = local_tag + 1
     
       p_taa_a = taa_a/seq_length
       p_taa_t = taa_t/seq_length
       #p_taa_c = taa_c/seq_length
       p_taa_g = taa_g/seq_length
       #print(p_taa_a)
       
       if p_taa_a == 0:
         pass
       elif p_taa_t == 0:
         pass  
       #elif p_taa_c == 0:
         #pass    
       elif p_taa_g == 0:
         pass
       
       else: 
         p_local_taa = local_taa/(p_taa_a*p_taa_a*p_taa_t*seq_length)
         p_local_tga = local_tga/(p_taa_a*p_taa_g*p_taa_t*seq_length)
         p_local_tag = local_tag/(p_taa_a*p_taa_g*p_taa_t*seq_length)
         
         total_transcript_prob_taa = total_transcript_prob_taa + (p_local_taa + p_local_tga + p_local_tag) 
         #print(total_transcript_prob_taa)'''
       
     elif read[stop_codon:cds_length] == 'TGA':
       stop_tga = stop_tga + 1
       utr_tga_transcripts = utr_tga_transcripts + 1
       utr_dict_tga[pos] = []
       stop_c = stop_c + 1
       total_tga = total_tga + 1
       
       for nucleo in range(0,len(cds)):
         if cds[nucleo] == 'A':
           tga_a = tga_a + 1
           
         elif cds[nucleo] == 'T':
           tga_t = tga_t + 1
           
         elif cds[nucleo] == 'C':
           tga_c = tga_c + 1
           
         elif cds[nucleo] == 'G':
           tga_g = tga_g + 1  
         
       utr_tga_whole_seq[pos] = [cds, len(cds)]
       for c in range(0,len(cds),3):
        triple = cds[c:c+3]
        utr_dict_tga[pos].append(triple)
        #utr_dict_tga[pos].append([triple,c])
        #print(triple)
        '''if triple == 'TAA':
          #print(triple)
          if utr_dict_tga[pos][0] == 0:
             utr_dict_tga[pos].pop(0)
             utr_dict_tga[pos].append([triple,c])
          else:
             utr_dict_tga[pos].append([triple,c])
             utr_tga_stops = utr_tga_stops + 1
             local_taa = local_taa + 1
          
        elif triple == 'TGA':
          #print(triple)
          if utr_dict_tga[pos][0] == 0:
             utr_dict_tga[pos].pop(0)
             utr_dict_tga[pos].append([triple,c])
          else:
             utr_dict_tga[pos].append([triple,c])
             utr_tga_stops = utr_tga_stops + 1
             local_tga = local_tga + 1
          
        elif triple == 'TAG':
          #print(triple)
          if utr_dict_tga[pos][0] == 0:
             utr_dict_tga[pos].pop(0)
             utr_dict_tga[pos].append([triple,c])
          else:
             utr_dict_tga[pos].append([triple,c]) 
             utr_tga_stops = utr_tga_stops + 1 
             local_tag = local_tag + 1
       
       p_tga_a = tga_a/seq_length
       p_tga_t = tga_t/seq_length
       #p_tga_c = tga_c/seq_length
       p_tga_g = tga_g/seq_length
       
       if p_tga_a == 0:
         pass
       elif p_tga_t == 0:
         pass  
       #elif p_tga_c == 0:
         #pass    
       elif p_tga_g == 0:
         pass
       
       else: 
         p_local_taa = local_taa/(p_tga_a*p_tga_a*p_tga_t*seq_length)
         p_local_tga = local_tga/(p_tga_a*p_tga_g*p_tga_t*seq_length)
         p_local_tag = local_tag/(p_tga_a*p_tga_g*p_tga_t*seq_length)
         
         total_transcript_prob_tga = total_transcript_prob_tga + (p_local_taa + p_local_tga + p_local_tag)'''
       
     elif read[stop_codon:cds_length] == 'TAG':
       stop_tag = stop_tag + 1
       stop_c = stop_c + 1
       utr_tag_transcripts = utr_tag_transcripts + 1
       utr_dict_tag[pos] = []
       total_tag = total_tag + 1
       
       for ntide in range(0,len(cds)):
         if cds[ntide] == 'A':
           tag_a = tag_a + 1
           
         elif cds[ntide] == 'T':
           tag_t = tag_t + 1
           
         elif cds[ntide] == 'C':
           tag_c = tag_c + 1
           
         elif cds[ntide] == 'G':
           tag_g = tag_g + 1  
         
       utr_tag_whole_seq[pos] = [cds, len(cds)]
       for o in range(0,len(cds),3):
        tripl = cds[o:o+3]
        utr_dict_tag[pos].append(tripl)
        '''if tripl == 'TAA':
          #print(triple)
          if utr_dict_tag[pos][0] == 0:
             utr_dict_tag[pos].pop(0)
             utr_dict_tag[pos].append([tripl,o])
          else:
             utr_dict_tag[pos].append([tripl,o])
             utr_tag_stops = utr_tag_stops + 1
             local_taa = local_taa + 1
          
        elif tripl == 'TGA':
          #print(triple)
          if utr_dict_tag[pos][0] == 0:
             utr_dict_tag[pos].pop(0)
             utr_dict_tag[pos].append([tripl,o])
          else:
             utr_dict_tag[pos].append([tripl,o])
             utr_tag_stops = utr_tag_stops + 1
             local_tga = local_tga + 1
          
        elif tripl == 'TAG':
          #print(triple)
          if utr_dict_tag[pos][0] == 0:
             utr_dict_tag[pos].pop(0)
             utr_dict_tag[pos].append([tripl,o])
          else:
             utr_dict_tag[pos].append([tripl,o])
             utr_tag_stops = utr_tag_stops + 1  
             local_tag = local_tag + 1
          
       p_tag_a = tag_a/seq_length
       p_tag_t = tag_t/seq_length
       #p_tag_c = tag_c/seq_length
       p_tag_g = tag_g/seq_length
       
       if p_tag_a == 0:
         pass
       elif p_tag_t == 0:
         pass  
       #elif p_tag_c == 0:
         #pass    
       elif p_tag_g == 0:
         pass
       
       else:     
         p_local_taa = local_taa/(p_tag_a*p_tag_a*p_tag_t*seq_length)
         p_local_tga = local_tga/(p_tag_a*p_tag_g*p_tag_t*seq_length)
         p_local_tag = local_tag/(p_tag_a*p_tag_g*p_tag_t*seq_length)
         
         total_transcript_prob_tag = total_transcript_prob_tag + (p_local_taa + p_local_tga + p_local_tag)'''
  
     else:
       pass 
       
    else:
      no_utr = no_utr + 1    

#print(len(utr_dict_tga.keys()))

def remove_copies(whole_seq_dict,not_copied_dict, refined_dict):
   
  for utr_id in whole_seq_dict.keys():
    copied_counter = 0
    #for utr_seq_compare in not_copied_dict.values():
    if whole_seq_dict[utr_id] not in not_copied_dict.values():
        copied_counter = copied_counter + 0
        
    #elif whole_seq_dict[utr_id] == utr_seq_compare:
        #copied_counter = copied_counter + 1
        
    elif whole_seq_dict[utr_id] in not_copied_dict.values():
        copied_counter = copied_counter + 1

    if copied_counter == 0:
      not_copied_dict[utr_id] = whole_seq_dict[utr_id]

    elif copied_counter > 0:
      continue
  
  for single_id in not_copied_dict.keys():
    similarity_counter = 0
    for utr_seq_compare in refined_dict.values():
      if not_copied_dict[single_id] not in utr_seq_compare:
          similarity_counter = similarity_counter + 0
          
      elif whole_seq_dict[single_id] == utr_seq_compare:
          similarity_counter = similarity_counter + 1
          
      elif whole_seq_dict[single_id] in utr_seq_compare:
          similarity_counter = similarity_counter + 1

    if similarity_counter == 0:
      refined_dict[single_id] = [not_copied_dict[single_id], len(not_copied_dict[single_id])]

    elif similarity_counter > 0:
      continue
  
non_copied_taa = {} 
encompassing_seq_taa = {}
remove_copies(utr_tag_whole_seq,non_copied_taa,encompassing_seq_taa)
 
#max_len_taa = max(utr_tag_whole_seq.values())

#print(max_len_taa)
 
#print(len(utr_dict_taa.keys()))
#print(len(non_copied_taa.keys()))
#print(len(encompassing_seq_taa.keys()))    

def gc_counter(seq_dict,gc_dict,seq_length_dict):  
  for a in seq_dict.keys():
    gc_dict[a] = []
    if len(seq_dict[a])%10 != 0:
      if len(seq_dict[a]) > 10:
        excess = len(seq_dict[a])%10
        gc_seq_a = seq_dict[a][0:-excess]
        gc_seq_excess = seq_dict[a][excess:]
        #print(len(gc_seq_a))
        for bin_30 in range(0,len(gc_seq_a),10):
          
          gc_count = 0
          for code in gc_seq_a[bin_30:bin_30+10]:
            for nuc in code:
              #print(nuc)
              if nuc == 'G':
                gc_count = gc_count + 1
              elif nuc == 'C':
                gc_count = gc_count + 1
          
          gc_per = gc_count/30 #This 90 is for the amount of nucleotides are in this bin
          gc_dict[a].append(gc_per)
      
        gc_count_u = 0  
        for code_u in gc_seq_excess:
          
          for nucu in code_u:
            if nucu == 'G':
                gc_count_u = gc_count_u + 1
            elif nucu == 'C':
                gc_count_u = gc_count_u + 1
        
        #print(a)
        #print(len(gc_seq_excess*3))        
        gc_per_u = gc_count_u/(len(gc_seq_excess)*3)  #The *3 takes into account that it is the codons *3 to make up the nucleotides since this length is unknown
        gc_dict[a].append(gc_per_u)     
      
      else:
        gc_count_small = 0  
        for code_small in seq_dict[a][0]:
          
          for nuc_small in code_small:
            if nuc_small == 'G':
                gc_count_small = gc_count_small + 1
            elif nuc_small == 'C':
                gc_count_small = gc_count_small + 1
                
        gc_per_small = gc_count_small/(len(seq_dict[a]*3))  #The *3 takes into account that it is the codons *3 to make up the nucleotides since this length is unknown
        gc_dict[a].append(gc_per_small)
       
    elif len(seq_dict[a])%10 == 0:
      for bin_30_a in range(0,len(seq_dict[a]),10):
        #print(bin_30_a)
        gc_count_a = 0
        for code_a in seq_dict[a][bin_30_a:bin_30_a+10]:
          for nuc_a in code_a:
            #print(nuc)
            if nuc_a == 'G':
              gc_count_a = gc_count_a + 1
            elif nuc_a == 'C':
              gc_count_a = gc_count_a + 1
        
        gc_per_a = gc_count_a/30
        gc_dict[a].append(gc_per_a) 

    seq_length_dict[a] = len(seq_dict[a])
    #if len(seq_dict[a][0]) == 20370:
      #print(a)
    
taa_gc_dict = {}
taa_gc_len_dict = {}         
gc_counter(utr_dict_taa,taa_gc_dict,taa_gc_len_dict)

tga_gc_dict = {}
tga_gc_len_dict = {}         
gc_counter(utr_dict_tga,tga_gc_dict,tga_gc_len_dict)

tag_gc_dict = {}
tag_gc_len_dict = {}         
gc_counter(utr_dict_tag,tag_gc_dict,tag_gc_len_dict)


max_len_taa = max(taa_gc_dict.values())
max_len_tga = max(tga_gc_len_dict.values())
max_len_tag = max(tag_gc_len_dict.values())
longest_key = list(taa_gc_len_dict.keys())
longest_value = list(taa_gc_len_dict.values())

taa_gc_len_sorted_dict = sorted(taa_gc_len_dict.values(),reverse=True)
sorted_taa_gc_dict = {}

#print(taa_gc_len_sorted_dict)
for highest in taa_gc_len_sorted_dict:
  for org_id in taa_gc_len_dict.keys():
  
    if highest == taa_gc_len_dict[org_id]:
      if org_id not in sorted_taa_gc_dict.keys():
        sorted_taa_gc_dict[org_id] = taa_gc_dict[org_id]
      else:
        continue
        
    else:
      continue
      
#sorted_taa_gc_dict_list = list(sorted_taa_gc_dict.keys())
#sorted_taa_gc_highest_key = taa_gc_len_sorted_dict[1]

#print(sorted_taa_gc_highest_key)

#print(sorted_taa_gc_highest_key)


#print(max(taa_gc_len_dict.values()))
#print(max(tga_gc_dict.values()))
#print(max(tag_gc_dict.values())))
#longest_id = longest_value.index(6790)
#print(len(taa_gc_dict['ENST00000295851.5']))

'''tga_gc_dict = {} 
tga_gc_len_dict = {}        
gc_counter(utr_dict_tga,tga_gc_dict, tga_gc_len_dict)



tag_gc_dict = {}  
tag_gc_len_dict = {}       
gc_counter(utr_dict_tag,tag_gc_dict, tag_gc_len_dict)'''
#print(utr_dict_taa['ENST00000334398.3'])
#print(taa_gc_dict['ENST00000334398.3']) 


#print(utr_dict_taa['ENST00000418956.2'])
#print(taa_gc_dict['ENST00000418956.2'])

#######################################################################
#Print GC dictionary out to a table format for R so that you can create graphs with it. 

'''taa_max_len = max(utr_taa_whole_seq.values())
tga_max_len = max(utr_tga_whole_seq.values())
tag_max_len = max(utr_tag_whole_seq.values())

print(taa_max_len)
print(tga_max_len)
print(tag_max_len)'''
#outfile = open('gc_content_for_three_prime_utr_taa.txt','w')

#if taa_max_len %30 == 0:
  

#outfile = open('gc_content_for_three_prime_utr_taa.txt','w')

#outfile.write('ID')
#outfile.write('\t')
#outfile.write('gc content')
#outfile.write('\n')

#for taa in taa_gc_dict.keys():
  #outfile.write(taa)
  #outfile.write('\t')
  #for gc_c in taa_gc_dict[taa]:
    #outfile.write(str(gc_c))
    #outfile.write('\t')
    
  #outfile.write('\n')
  
#outfile.close()


#outfile2 = open('gc_content_for_three_prime_utr_tga.txt','w')

'''outfile2.write('ID')
outfile2.write('\t')
outfile2.write('gc content')
outfile2.write('\n')'''

'''for tga in tga_gc_dict.keys():
  outfile2.write(tga)
  outfile2.write('\t')
  for gc_a in tga_gc_dict[tga]:
    outfile2.write(str(gc_a))
    outfile2.write('\t')
    
  outfile2.write('\n')
  
outfile2.close()


outfile3 = open('gc_content_for_three_prime_utr_tag.txt','w')'''

'''outfile3.write('ID')
outfile3.write('\t')
outfile3.write('gc content')
outfile3.write('\n')'''

'''for tag in tag_gc_dict.keys():
  outfile3.write(tag)
  outfile3.write('\t')
  for gc_g in tag_gc_dict[tag]:
    outfile3.write(str(gc_g))
    outfile3.write('\t')
    
  outfile3.write('\n')
  
outfile3.close()'''


def dense_outfile(out_dict,dense_name):
  outfile2 = open(dense_name,'w')
  
  for out_id in out_dict.keys():
    outfile2.write(out_id)
    outfile2.write('\t')
    for stop_dense in out_dict[out_id]:
      outfile2.write(str(stop_dense))
      outfile2.write('\t')
    outfile2.write('\n')
   
  outfile2.close()
  
dense_outfile(sorted_taa_gc_dict,'gc_short_len_taa.txt')