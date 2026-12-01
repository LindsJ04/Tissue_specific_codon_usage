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


#########################################################################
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
      #for utr_seq_compare in refined_dict.values():
      if not_copied_dict[single_id] not in refined_dict.values():
          similarity_counter = similarity_counter + 0
          
      elif whole_seq_dict[single_id] == utr_seq_compare:
          similarity_counter = similarity_counter + 1
          
      #elif whole_seq_dict[single_id] in utr_seq_compare:
          #similarity_counter = similarity_counter + 1

      if similarity_counter == 0:
        refined_dict[single_id] = [not_copied_dict[single_id]] #, len(not_copied_dict[single_id])
  
      elif similarity_counter > 0:
        continue
  

#########################################################################

 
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

taa_density_dict = {}
tga_density_dict = {}
tag_density_dict = {}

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
      cds = cds[:3000]
      
      
      seq_length = len(cds) 
         
    #else:
      #same = same + 1
      #seq_length = len(cds)  
    
         
       
    #if seq_length > 0:  
     #used = used +1  
     
      if read[stop_codon:cds_length] == 'TAA':
        stop_taa = stop_taa + 1
        utr_dict_taa[pos] = []
        utr_taa_transcripts = utr_taa_transcripts + 1
        #utr_dict_taa[pos] = []
        total_taa = total_taa + 1
        
        '''for nucleotide in range(0,len(cds)):
          #print(nucleotide)
          if cds[nucleotide] == 'A':
            taa_a = taa_a + 1
            
          elif cds[nucleotide] == 'T':
            taa_t = taa_t + 1
            
          elif cds[nucleotide] == 'C':
            taa_c = taa_c + 1
            
          elif cds[nucleotide] == 'G':
            taa_g = taa_g + 1  '''
        
        utr_taa_whole_seq[pos] = cds
          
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
        
        taa_taa_dens = local_taa/seq_length
        taa_tga_dens = local_tga/seq_length
        taa_tag_dens = local_tag/seq_length
        
        taa_density_dict[pos] = ['TAA',local_taa,taa_taa_dens,'TGA',local_tga,taa_tga_dens,'TAG',local_tag,taa_tag_dens]'''
               
      elif read[stop_codon:cds_length] == 'TGA':
        stop_tga = stop_tga + 1
        utr_tga_transcripts = utr_tga_transcripts + 1
        utr_dict_tga[pos] = []
        stop_c = stop_c + 1
        total_tga = total_tga + 1
        
        '''for nucleo in range(0,len(cds)):
          if cds[nucleo] == 'A':
            tga_a = tga_a + 1
            
          elif cds[nucleo] == 'T':
            tga_t = tga_t + 1
            
          elif cds[nucleo] == 'C':
            tga_c = tga_c + 1
            
          elif cds[nucleo] == 'G':
            tga_g = tga_g + 1  '''
          
        utr_tga_whole_seq[pos] = cds
        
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
        
          
        tga_taa_dens = local_taa/seq_length
        tga_tga_dens = local_tga/seq_length
        tga_tag_dens = local_tag/seq_length
        
        tga_density_dict[pos] = ['TAA',local_taa,tga_taa_dens,'TGA',local_tga,tga_tga_dens,'TAG',local_tag,tga_tag_dens]  '''
        
      elif read[stop_codon:cds_length] == 'TAG':
        stop_tag = stop_tag + 1
        stop_c = stop_c + 1
        utr_tag_transcripts = utr_tag_transcripts + 1
        utr_dict_tag[pos] = []
        total_tag = total_tag + 1
        
        '''for ntide in range(0,len(cds)):
           if cds[ntide] == 'A':
             tag_a = tag_a + 1
             
           elif cds[ntide] == 'T':
             tag_t = tag_t + 1
             
           elif cds[ntide] == 'C':
             tag_c = tag_c + 1
             
           elif cds[ntide] == 'G':
             tag_g = tag_g + 1  '''
         
        utr_tag_whole_seq[pos] = cds  
        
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
        
        tag_taa_dens = local_taa/seq_length
        tag_tga_dens = local_tga/seq_length
        tag_tag_dens = local_tag/seq_length
        
        tag_density_dict[pos] = ['TAA',local_taa,tag_taa_dens,'TGA',local_tga,tag_tga_dens,'TAG',local_tag,tag_tag_dens]'''
        
      else:
        pass 
       
    else:
      no_utr = no_utr + 1    


non_copied_taa = {} 
encompassing_seq_taa = {}
remove_copies(utr_tag_whole_seq,non_copied_taa,encompassing_seq_taa)

taa_density_dict = {}
tga_density_dict = {}
tag_density_dict = {}

def density_counter(non_copy_seq_dict,seq_dict,dense_dict,stop_choice,expected_dict):
  for info in non_copy_seq_dict.keys():
    dense_dict[info] = []
    expected_dict[info] = []
    #dense_dict_tga[info] = []
    #dense_dict_tag[info] = []
    
    for dense_bins in range(0,len(seq_dict[info]),10):
      taa_count = 0
      tga_count = 0
      tag_count = 0
      t_dense = 0
      g_dense = 0
      a_dense = 0
      
      #print(dense_bins)
      for content in seq_dict[info][dense_bins:dense_bins+10]:
        #print(content)
        
        if content == 'TAA':
          taa_count = taa_count + 1
        
        elif content == 'TGA':
          tga_count = tga_count + 1
          
        elif content == 'TAG':
          tag_count = tag_count + 1
       
        for nuc in content:
          
          if nuc == 'T':
            t_dense = t_dense + 1
            
          elif nuc == 'G':
            g_dense = g_dense + 1
            
          elif nuc == 'A':
            a_dense = a_dense + 1
      
      t_prob = t_dense/30
      g_prob = g_dense/30
      a_prob = a_dense/30
        
      if stop_choice == 'TAA':
        taa_dense = taa_count/10
        dense_dict[info].append(taa_dense)
        
        taa_expected = t_prob*a_prob*a_prob #the 30 comes from the count of nucleotides in this set bin of 10 codons. You don't multiply by anything if you're trying to compare these results with another graph
        expected_dict[info].append(taa_expected)
      
      elif stop_choice == 'TGA':
        tga_dense = tga_count/10
        dense_dict[info].append(tga_dense)
        
        tga_expected = t_prob*g_prob*a_prob #the 30 comes from the count of nucleotides in this set bin of 10 codons
        expected_dict[info].append(tga_expected)
        
      elif stop_choice == 'TAG':
        tag_dense = tag_count/10
        dense_dict[info].append(tag_dense)
        
        tag_expected = t_prob*g_prob*a_prob #the 30 comes from the count of nucleotides in this set bin of 10 codons
        expected_dict[info].append(tag_expected)
       
      #dense_dict[info].append(taa_dense)
      #dense_dict_tga[info].append(tga_dense) 
      #dense_dict_tag[info].append(tag_dense)  

#print(len(tga_density_dict.keys()))
def output_file(dict_needed, filename):
  outfile = open(filename,'w')
  
  
  outfile.write('ID')
  outfile.write('\t')
  outfile.write('TAA Local Count')
  outfile.write('\t')
  outfile.write('TAA Local Density')
  outfile.write('\t')
  outfile.write('TGA Local Count')
  outfile.write('\t')
  outfile.write('TGA Local Density')
  outfile.write('\t')
  outfile.write('TAG Local Count')
  outfile.write('\t')
  outfile.write('TAG Local Density')
  outfile.write('\n')
  
  for taa_stops in dict_needed.keys():
    outfile.write(taa_stops)
    outfile.write('\t')
    outfile.write(str(dict_needed[taa_stops][1]))
    outfile.write('\t')
    outfile.write(str(dict_needed[taa_stops][2]))
    outfile.write('\t')
    outfile.write(str(dict_needed[taa_stops][4]))
    outfile.write('\t')
    outfile.write(str(dict_needed[taa_stops][5]))
    outfile.write('\t')
    outfile.write(str(dict_needed[taa_stops][7]))
    outfile.write('\t')
    outfile.write(str(dict_needed[taa_stops][8]))
    outfile.write('\n')
    
  outfile.close()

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

taa_expected_dict = {}
tga_expected_dict = {}
tag_expected_dict = {}

density_counter(encompassing_seq_taa,utr_dict_tag,taa_density_dict,'TAA',taa_expected_dict)  
#dense_outfile(taa_density_dict,'density_short_len_taa_taa_no_copies.txt')

density_counter(encompassing_seq_taa,utr_dict_tag,tga_density_dict,'TGA',tga_expected_dict)  
#dense_outfile(tga_density_dict,'density_short_len_taa_tga_no_copies.txt')

density_counter(encompassing_seq_taa,utr_dict_tag,tag_density_dict,'TAG',tag_expected_dict)  
#dense_outfile(tag_density_dict,'density_short_len_taa_tag_no_copies.txt')

dense_outfile(taa_expected_dict,'expected_density_short_len_tag_taa_no_copies.txt')
dense_outfile(tga_expected_dict,'expected_density_short_len_tag_tga_no_copies.txt')
dense_outfile(tag_expected_dict,'expected_density_short_len_tag_tag_no_copies.txt')

#print(len(utr_taa_whole_seq.keys()))

#print(utr_dict_taa['ENST00000404702.3'])
#print(taa_density_dict['ENST00000404702.3'])
#output_file(taa_density_dict,'density_measure_full_length_taa.txt')