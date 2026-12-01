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
    
         
       
    if seq_length > 0:  
     used = used +1  
     if read[stop_codon:cds_length] == 'TAA':
       stop_taa = stop_taa + 1
       utr_dict_taa[pos] = [0]
       utr_taa_transcripts = utr_taa_transcripts + 1
       #utr_dict_taa[pos] = []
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
         
       for codon in range(0,len(cds),3):
        triplet = cds[codon:codon+3]
        #print(triplet)
        
        if triplet == 'TAA':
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
         #print(total_transcript_prob_taa)
       
     elif read[stop_codon:cds_length] == 'TGA':
       stop_tga = stop_tga + 1
       utr_tga_transcripts = utr_tga_transcripts + 1
       utr_dict_tga[pos] = [0]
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
         
       
       for c in range(0,len(cds),3):
        triple = cds[c:c+3]
        
        #utr_dict_tga[pos].append([triple,c])
        #print(triple)
        if triple == 'TAA':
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
         
         total_transcript_prob_tga = total_transcript_prob_tga + (p_local_taa + p_local_tga + p_local_tag)
       
     elif read[stop_codon:cds_length] == 'TAG':
       stop_tag = stop_tag + 1
       stop_c = stop_c + 1
       utr_tag_transcripts = utr_tag_transcripts + 1
       utr_dict_tag[pos] = [0]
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
         
       
       for o in range(0,len(cds),3):
        tripl = cds[o:o+3]
        
        if tripl == 'TAA':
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
         
         total_transcript_prob_tag = total_transcript_prob_tag + (p_local_taa + p_local_tga + p_local_tag)
  
     else:
       pass 
       
    else:
      no_utr = no_utr + 1      

#final_prob_taa = total_transcript_prob_taa/total_taa 
#final_prob_tga = total_transcript_prob_tga/total_tga
#final_prob_tag = total_transcript_prob_tag/total_tag
    
#taa_stop_average = utr_taa_stops/utr_taa_transcripts  
#tga_stop_average = utr_tga_stops/utr_tga_transcripts 
#tag_stop_average = utr_tag_stops/utr_tag_transcripts 
########################################################################## 

 
##############################################################################################################
def removing_empty_lists(cluttered_dict_keys,cluttered_dict):
  for empty in cluttered_dict_keys:
    if cluttered_dict[empty][0] == 0: #We need to remove the null/empty list parts
      del cluttered_dict[empty]
    
    else:
      continue


##############################################################################################################
#This section is for looking at the first set of stop triplets after the initial stop codon for the CDS. 
#The dictionaries needed for this are utr_dict_tag, utr_dict_tga, utr_dict_taa
#print(len(utr_dict_taa))

removing_empty_lists(list(utr_dict_taa.keys()),utr_dict_taa)
removing_empty_lists(list(utr_dict_tga.keys()),utr_dict_tga)
removing_empty_lists(list(utr_dict_tag.keys()),utr_dict_tag)
#print(utr_dict_taa['ENST00000250838.4'])
#print(len(utr_dict_taa))

first_taa_taa = 0 
first_taa_taa_distance = 0
first_taa_tga = 0
first_taa_tga_distance = 0
first_taa_tag = 0 
first_taa_tag_distance = 0

first_tga_taa = 0 
first_tga_taa_distance = 0
first_tga_tga = 0
first_tga_tga_distance = 0
first_tga_tag = 0
first_tga_tag_distance = 0

first_tag_taa = 0 
first_tag_taa_distance = 0
first_tag_tga = 0
first_tag_tga_distance = 0
first_tag_tag = 0
first_tag_tag_distance = 0

#taa_list = list(utr_dict_taa.keys())
#third = taa_list[-9]
#second = taa_list[-28]
#print(third)
#print(second)
#print(utr_dict_taa[third])
#print(utr_dict_taa[second])
for taa_list in utr_dict_taa.keys():
  stop_check_t = []
  stop_check_pos = []
  
  for stopped in range(0,len(utr_dict_taa[taa_list])):
    #stopped = utr_dict_taa[taa_list][0][0]
    #print(utr_dict_taa[taa_list])
    #print(utr_dict_taa[taa_list][stopped])
    
    if utr_dict_taa[taa_list][stopped][0] == 'TAA':
      if 'T' not in stop_check_t:
        #print('TAA')
        #first_taa_taa = first_taa_taa + 1
        stop_check_t.append('T')
        first_taa_taa_distance = first_taa_taa_distance + utr_dict_taa[taa_list][stopped][1]
        stop_check_pos.append(utr_dict_taa[taa_list][stopped][1])
        
    elif utr_dict_taa[taa_list][stopped][0] == 'TGA':
      if 'G' not in stop_check_t:
        #print('TGA')
        #continue
      #else:
        stop_check_t.append('G')
        #first_taa_tga = first_taa_tga + 1
        first_taa_tga_distance = first_taa_tga_distance + utr_dict_taa[taa_list][stopped][1]
        stop_check_pos.append(utr_dict_taa[taa_list][stopped][1])
        
    elif utr_dict_taa[taa_list][stopped][0] == 'TAG':
      if 'A' not in stop_check_t:
        #print('TAG')
        #continue
      #else:
        stop_check_t.append('A')
        #first_taa_tag = first_taa_tag + 1
        first_taa_tag_distance = first_taa_tag_distance + utr_dict_taa[taa_list][stopped][1]
        stop_check_pos.append(utr_dict_taa[taa_list][stopped][1])
                
  #print(stop_check_pos)
  #print(utr_dict_taa[taa_list])'''
    
for tga_list in utr_dict_tga.keys():
  stop_check_g = []
    
  for stopped_g in range(0,len(utr_dict_tga[tga_list])):
    #first_triplet_tga = utr_dict_tga[tga_list][0][0]
    if utr_dict_tga[tga_list][stopped_g][0] == 'TAA':
      if 'T' not in stop_check_g:
        stop_check_g.append('T')
        #first_tga_taa = first_tga_taa + 1
        first_tga_taa_distance = first_tga_taa_distance + utr_dict_tga[tga_list][stopped_g][1]
      
      
    elif utr_dict_tga[tga_list][stopped_g][0] == 'TGA':
      if 'G' not in stop_check_g:
        stop_check_g.append('G')
        #first_tga_tga = first_tga_tga + 1
        first_tga_tga_distance = first_tga_tga_distance + utr_dict_tga[tga_list][stopped_g][1]
      
    elif utr_dict_tga[tga_list][stopped_g][0] == 'TAG':
      if 'A' not in stop_check_g:
        stop_check_g.append('A')
        #first_tga_tag = first_tga_tag + 1
        first_tga_tag_distance = first_tga_tag_distance + utr_dict_tga[tga_list][stopped_g][1]


    
for tag_list in utr_dict_tag.keys():
  stop_check_a = []
    
  for stopped_a in range(0,len(utr_dict_tag[tag_list])):
    #first_triplet_tag = utr_dict_tag[tag_list][0][0]
    if utr_dict_tag[tag_list][stopped_a][0] == 'TAA':
      if 'T' not in stop_check_a:
        stop_check_a.append('T')
        #first_tag_taa = first_tag_taa + 1
        first_tag_taa_distance = first_tag_taa_distance + utr_dict_tag[tag_list][stopped_a][1]
      
    elif utr_dict_tag[tag_list][stopped_a][0] == 'TGA':
      if 'G' not in stop_check_a:
        stop_check_a.append('G')
        #first_tag_tga = first_tag_tga + 1
        first_tag_tga_distance = first_tag_tga_distance + utr_dict_tag[tag_list][stopped_a][1]
      
    elif utr_dict_tag[tag_list][stopped_a][0] == 'TAG':
      if 'A' not in stop_check_a:
        stop_check_a.append('A')
        #first_tag_tag = first_tag_tag + 1
        first_tag_tag_distance = first_tag_tag_distance + utr_dict_tag[tag_list][stopped_a][1]
 
 
mean_distance_taa_taa = first_taa_taa_distance/len(utr_dict_taa)  
mean_distance_taa_tga = first_taa_tga_distance/len(utr_dict_taa)
mean_distance_taa_tag = first_taa_tag_distance/len(utr_dict_taa)
print(len(utr_dict_taa))
mean_distance_tga_taa = first_tga_taa_distance/len(utr_dict_tga)
mean_distance_tga_tga = first_tga_tga_distance/len(utr_dict_tga)
mean_distance_tga_tag = first_tga_tag_distance/len(utr_dict_tga)
print(len(utr_dict_tga))
mean_distance_tag_taa = first_tag_taa_distance/len(utr_dict_tag)
mean_distance_tag_tga = first_tag_tga_distance/len(utr_dict_tag)
mean_distance_tag_tag = first_tag_tag_distance/len(utr_dict_tag)
print(len(utr_dict_tag))

print(mean_distance_taa_taa)
print(mean_distance_taa_tga)
print(mean_distance_taa_tag)
print('\n')
print(mean_distance_tga_taa)
print(mean_distance_tga_tga)
print(mean_distance_tga_tag)
print('\n') 
print(mean_distance_tag_taa)
print(mean_distance_tag_tga)
print(mean_distance_tag_tag)
###########################################################################

#print(taa_gc_dict)
#for test in utr_dict_taa.keys():
  #print(utr_dict_taa[test][0])
#print(utr_dict_tga['ENST00000306609.4'])
#print(utr_dict_taa)
#print(len(utr_dict_tga.keys()))
#print(len(utr_dict_tag.keys()))
#print(no_stop)
#print(len(transcript_id_dict.keys()))
#print(no_cds)
#print(adjusted)
#print(no_utr)
#print(total_transcript_prob_taa)
#print(total_transcript_prob_tga)
#print(total_transcript_prob_tag)
#print(same)
#print(used)
#print(final_prob_taa)
#print(final_prob_tga)
#print(final_prob_tag)