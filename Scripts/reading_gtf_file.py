file = open('./GRCh38v26/gencode.v26.annotation.gtf','r')


transcript_id_and_len = {}

exon_len = 0
cds_len = 0

cds_places = []
#start_position = 0
trans_id = ''
st_exon = ''
full_reading_score = 0
positive = 0
negative = 0

for line in file: 
    if '##' in line:
        pass
    
    else: 
        
        
        tran = line.strip().split('\t')
        tran = list(tran)
        if full_reading_score != 5:        
         if tran[2] == 'transcript':
             exon_id_and_loc = {}
             cds_id_and_loc = {}
             start_id_and_loc = {}
             stop_id_and_loc = {}
             full_reading_score = 0
             full_reading = ''
             positive = 0
             negative = 0
             id_loc = {}
             exon_places = []
             start_places = []
             
             exon_len = 0
             cds_len = 0  
             start_position = 0
             cds_places.clear()
             
             extra = tran[8]
             empty = extra.strip().split(';')
             exon_places.clear()        
             
             if tran[6] == '+':
              positive += 1
              
             elif tran[6] == '-':
              negative += 1
             
             for pro in empty:                       
                 if pro == ' transcript_type "protein_coding"':
                     
                     if 't' not in full_reading:
                      full_reading += 't'
                      full_reading_score += 1
                      
                     for t_id in empty:                       
                         if ' transcript_id' in t_id:
                             tr_id = t_id.strip().split(' ')
                             enst = tr_id[1]
                             enst = enst.replace('"','')
                             enst = enst.replace(';','')
                             trans_id = enst                       
                         
         elif tran[2] == 'exon':
             exon_places.append(int(tran[3]))
             
             ident = tran[8].strip().split(';')
             
             for i in ident:                       
                 if i == ' transcript_type "protein_coding"':
                     if 'e' not in full_reading:
                      full_reading += 'e'
                      full_reading_score += 1
                      
                     exon_len += (int(tran[4]) - int(tran[3])) + 1
                     for e_id in range(len(ident)):
                         if 'exon_id' in ident[e_id]:
                             comp = ident[e_id].strip().split(' ')
                             comstr = comp[1]
                             comstr = comstr.replace('"','')
                             comstr = comstr.replace(';','') 
                             exon_id_and_loc[comstr] = [tran[3],tran[4]]
             
                 
                     
                     
         elif tran[2] == 'CDS':
             
             c_id = tran[8].strip().split(';')
             
             for c in c_id:                       
                 if c == ' transcript_type "protein_coding"':
                     if 'c' not in full_reading:
                      full_reading += 'c'
                      full_reading_score += 1
                      
                     cds_len += (int(tran[4]) - int(tran[3])) + 1
                     #print(cds_len)
                     for cds_id in range(len(c_id)):
                         if 'exon_id' in c_id[cds_id]:
                             identity = c_id[cds_id].strip().split(' ')
                             cds_str = identity[1]
                             cds_str = cds_str.replace('"','')
                             cds_str = cds_str.replace(';','')
                             cds_id_and_loc[cds_str] = [tran[3],tran[4]]
             #Creating a dictionary with the exon id assigned with it's position on the whole genome
                                     
                             
         elif tran[2] == 'start_codon':
             start = tran[8].strip().split(';')
             
             for s in start: 
                 if s == ' transcript_type "protein_coding"':
                     if 's' not in full_reading:
                      full_reading += 's'
                      full_reading_score += 1
                      
                     for s_id in range(len(start)):
                         if 'exon_id' in start[s_id]:
                             first = start[s_id].strip().split(' ')
                             s_exon = first[1]
                             s_exon = s_exon.replace('"','')
                             s_exon = s_exon.replace(';','')
                             st_exon = str(s_exon)
                             start_places.append(tran[3])
                             start_places.append(tran[4])
                             
         
                                                                  
         elif tran[2] == 'stop_codon':
             end = tran[8].strip().split(';')                           
                  
             for pro in end:                       
                 if pro == ' transcript_type "protein_coding"':
                    if 'o' not in full_reading:
                     full_reading += 'o'
                     full_reading_score += 1
                     
                    cds_len += 3 #(int(tran[4]) - int(tran[3])) + 1
                    #print(cds_len)
                    '''for pro_exon in range(len(end)):
                        if 'exon_id' in end[pro_exon]:
                            pro_line = end[pro_exon].strip().split(' ')
                            stop_exon = pro_line[1]
                            stop_exon = stop_exon.replace('"','')
                            stop_exon = stop_exon.replace(';','')
                            stop_id_and_loc[stop_exon] = [tran[3],tran[4]]'''
                           
                   
        
         
                  
        elif full_reading_score == 5:
         full_reading_score = 0
              
         start_id_and_loc[st_exon] = [start_places[0],start_places[1]]
         if positive == 1:
                  beg_start_forward = list(start_id_and_loc.keys())
                  start_position += (int(start_id_and_loc[beg_start_forward[0]][0]) - int(exon_id_and_loc[beg_start_forward[0]][0])) + 1
                                            
                  #start_position += (int(cds_id_and_loc[beg_start_forward[0]][0]) - int(exon_id_and_loc[beg_start_forward[0]][0])) + 1
                  #print(start_position)
                  #now to find if there are any exons that occur before this exon
                  exon_list_forward = list(exon_id_and_loc.keys())
                  cds_appear = beg_start_forward[0]
                  start_exon_forward = exon_list_forward.index(cds_appear)
                  for former in range(len(exon_list_forward)):
                   if former < start_exon_forward:
                    start_position += (int(exon_id_and_loc[exon_list_forward[former]][1]) - int(exon_id_and_loc[exon_list_forward[former]][0])) +1
                                                    
                  transcript_id_and_len[trans_id] = [start_position,cds_len]
                  #break
                                        
         elif negative == 1:
                  beg_start_backward = list(start_id_and_loc.keys())
                  start_position += (int(exon_id_and_loc[beg_start_backward[0]][1]) - int(start_id_and_loc[beg_start_backward[0]][1])) + 1
                                            
                  #start_position += (int(exon_id_and_loc[beg_start_backward[0]][1]) - int(cds_id_and_loc[beg_start_backward[0]][1])) + 1
                  #now to find if there are any exons that occur before this exon
                  exon_list_backward = list(exon_id_and_loc.keys())
                  cds_appear = beg_start_backward[0]
                  start_exon_backward = exon_list_backward.index(cds_appear)
                  for former in range(len(exon_list_backward)):
                   if former < start_exon_backward:
                    start_position += (int(exon_id_and_loc[exon_list_backward[former]][1]) - int(exon_id_and_loc[exon_list_backward[former]][0])) +1
                                                    
                  transcript_id_and_len[trans_id] = [start_position,cds_len]
                    
outfile = open('v26.Transcript_id_start_cds_len.txt','w')

for space in range(3):
    outfile.write('-')
    outfile.write('\t')
    
outfile.write('\n')

for t_id in transcript_id_and_len.keys():
    outfile.write(str(t_id))
    outfile.write('\t')
    outfile.write(str(transcript_id_and_len[t_id][0]))
    outfile.write('\t')
    outfile.write(str(transcript_id_and_len[t_id][1]))
    outfile.write('\n')

outfile.close()                              
    
