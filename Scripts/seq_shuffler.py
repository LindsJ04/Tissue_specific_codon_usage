import random
import math

def swapping_sequence(first_list, second_list, r1, r2): #This is the function we will be using to swap the codons between the two lists. 
     
    r1_sequence = first_list[r1] #Pull out the value first 
    r2_sequence = second_list[r2]

    first_list.pop(r1) #remove the value from the list so that another value can take it's spot
    second_list.pop(r2)
    
    first_list.insert(r1,r2_sequence) #Place the value in the index position from where the other value was taken from. 
    second_list.insert(r2,r1_sequence)
  
    
def shuffling_single_seq(original_dict, shuffled_dict): #This function will swap the positions of the codons with its own sequence, not another sequence
  for side in original_dict.keys():
    original_list = original_dict[side]
    for spot in range(0,len(original_dict[side])):
        random.shuffle(original_list)
        
    shuffled_dict[side] = original_list

def extracting_sequences(file_name, output_dictionary,key_list):
  for lines in file_name:
    seq = lines.strip().split('\t') 
    #Before putting it into the dictionary, separate the sequence into codons.
    seq_1 = [] 
    seq_2 = []
    
    for codon in range(0,len(seq[1]),3):
     triplet = seq[1][codon:codon+3]
     #print(triplet)
     seq_1.append(triplet)
    
    if len(seq[2]) %3 == 0: 
      for codon in range(0,len(seq[2]),3):
        triplet_2 = seq[2][codon:codon+3]
        seq_2.append(triplet_2) 
    else:
      end_part = len(seq[2]) % 3      
      if end_part == 2:
        corrected_seq = seq[2][:-2]
        for c in range(0,len(corrected_seq),3):
         triplet_3 = corrected_seq[c:c+3]
         seq_2.append(triplet_3)
        
        seq_2.append(seq[2][-2:])
        
      elif end_part == 1:
        corrected_seq_2 = seq[2][:-1]
        for o in range(0,len(corrected_seq_2),3):
         triplet_4 = corrected_seq_2[o:o+3]
         seq_2.append(triplet_4)
      
        seq_2.append(seq[2][-1:])
        
    
    #print(seq_2)   
    output_dictionary[(seq[0],'Left')] = seq_1
    output_dictionary[(seq[0],'Right')] = seq_2
    key_list.append(seq[0])
########################################################
original_file = open('end_sequence_for_motifs_tag_heart_for_shuffle.txt','r')

non_shuffled_dict = {}
same_seq_shuffled = {}
key_list = []


extracting_sequences(original_file,non_shuffled_dict,key_list)
#print(non_shuffled_dict)
shuffling_single_seq(non_shuffled_dict,same_seq_shuffled)
#print(same_seq_shuffled)
swaps = key_list

for i in range(0,len(swaps)):
  max_left = len(non_shuffled_dict[(swaps[i],'Left')]) - 1
  max_right = len(non_shuffled_dict[(swaps[i],'Right')]) - 1
  for j in range(0,len(swaps)):
    r1 = random.randint(0,max_left)
    r2 = random.randint(0,max_right)
    swapping_sequence(non_shuffled_dict[(swaps[i],'Left')], non_shuffled_dict[(swaps[i],'Right')], r1, r2)
    
#print(non_shuffled_dict)
    
'''outfile = open('shuffled_sequence_motif_heart_tga_left.fa','w')
out1 = open('shuffled_sequence_motif_heart_tga_right.fa','w')

for out in range(0,len(swaps)):
  outfile.write('>')
  outfile.write(str(swaps[out]))
  outfile.write('\n')
  #str1 = ''.join(non_shuffled_dict[(swaps[out],'Left')])
  outfile.write(str(''.join(str(a) for a in non_shuffled_dict[(swaps[out],'Left')])))
  outfile.write('\n')
  outfile.write('\n')
  out1.write('>')
  out1.write(str(swaps[out]))
  out1.write('\n')
  #str2 = ''.join(non_shuffled_dict[(swaps[out],'Right')])
  out1.write(str(''.join(str(b) for b in non_shuffled_dict[(swaps[out],'Right')])))
  out1.write('\n')
  out1.write('\n')

out1.close()  
outfile.close()'''

outfile2 = open('shuffled_self_sequence_motif_heart_tag_left.fa','w')
out2 = open('shuffled_self_sequence_motif_heart_tag_right.fa','w')

for out in range(0,len(swaps)):
  outfile2.write('>')
  outfile2.write(str(swaps[out]))
  outfile2.write('\n')
  #str3 = ''.join(same_seq_shuffled[(swaps[out],'Left')])
  outfile2.write(str(''.join(str(c) for c in same_seq_shuffled[(swaps[out],'Left')])))
  outfile2.write('\n')
  outfile2.write('\n')
  out2.write('>')
  out2.write(str(swaps[out]))
  out2.write('\n')
  #str4 = ''.join(same_seq_shuffled[(swaps[out],'Right')])
  out2.write(str(''.join(str(d) for d in same_seq_shuffled[(swaps[out],'Right')])))
  out2.write('\n')
  out2.write('\n')

out2.close()  
outfile2.close()