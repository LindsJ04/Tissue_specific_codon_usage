shuffle_1 = open('adipose_isoform_codon_table_abs_freq(original).txt','r')
shuffle_2 = open('adrenal_isoform_codon_table_abs_freq(original).txt','r')
shuffle_3 = open('brain_isoform_codon_table_abs_freq(original).txt','r')
shuffle_4 = open('breast_isoform_codon_table_abs_freq(original).txt','r')
shuffle_5 = open('colon_isoform_codon_table_abs_freq(original).txt','r')
shuffle_6 = open('heart_isoform_codon_table_abs_freq(original).txt','r')
shuffle_7 = open('kidney_isoform_codon_table_abs_freq(original).txt','r')
shuffle_8 = open('leukocyte_isoform_codon_table_abs_freq(original).txt','r')
shuffle_9 = open('liver_isoform_codon_table_abs_freq(original).txt','r')
shuffle_10 = open('lung_isoform_codon_table_abs_freq(original).txt','r')
shuffle_11 = open('lymph_isoform_codon_table_abs_freq(original).txt','r')
shuffle_12 = open('ovary_isoform_codon_table_abs_freq(original).txt','r')
shuffle_13 = open('prostate_isoform_codon_table_abs_freq(original).txt','r')
shuffle_14 = open('skeletal_isoform_codon_table_abs_freq(original).txt','r')
shuffle_15 = open('testis_isoform_codon_table_abs_freq(original).txt','r')
shuffle_16 = open('thyroid_isoform_codon_table_abs_freq(original).txt','r')

def reading_in_files(filename,file_dictionary):
 for line in filename:
  codon_and_freq = line.strip().split('\t')
  file_dictionary[codon_and_freq[0]].append(codon_and_freq[2]) #2 = frequency, #3 = p-values, #4 = delta 
  
  
codon_dictionary = {} 
codon_amino = {}
for line in shuffle_1:
  codon_and_freq = line.strip().split('\t')
  codon_amino[codon_and_freq[0]] = codon_and_freq[1]
  codon_dictionary[codon_and_freq[0]] = [codon_and_freq[2]]

#reading_in_files(shuffle_1,codon_dictionary)
reading_in_files(shuffle_2,codon_dictionary)
reading_in_files(shuffle_3,codon_dictionary)
reading_in_files(shuffle_4,codon_dictionary)
reading_in_files(shuffle_5,codon_dictionary)
reading_in_files(shuffle_6,codon_dictionary)
reading_in_files(shuffle_7,codon_dictionary)
reading_in_files(shuffle_8,codon_dictionary)
reading_in_files(shuffle_9,codon_dictionary)
reading_in_files(shuffle_10,codon_dictionary)
reading_in_files(shuffle_11,codon_dictionary)
reading_in_files(shuffle_12,codon_dictionary)
reading_in_files(shuffle_13,codon_dictionary)
reading_in_files(shuffle_14,codon_dictionary)
reading_in_files(shuffle_15,codon_dictionary)
reading_in_files(shuffle_16,codon_dictionary)

outfile = open('tissue_absolute_frequency_compiled.txt','w')

outfile.write('Codon')
outfile.write('\t')
outfile.write('Amino Acid')
outfile.write('\t')
outfile.write('Adipose')
outfile.write('\t')
outfile.write('Adrenal')
outfile.write('\t')
outfile.write('Brain')
outfile.write('\t')
outfile.write('Breast')
outfile.write('\t')
outfile.write('Colon')
outfile.write('\t')
outfile.write('Heart')
outfile.write('\t')
outfile.write('Kidney')
outfile.write('\t')
outfile.write('Leukocyte')
outfile.write('\t')
outfile.write('Liver')
outfile.write('\t')
outfile.write('Lung')
outfile.write('\t')
outfile.write('Lymph')
outfile.write('\t')
outfile.write('Ovary')
outfile.write('\t')
outfile.write('Prostate')
outfile.write('\t')
outfile.write('Skeletal')
outfile.write('\t')
outfile.write('Testis')
outfile.write('\t')
outfile.write('Thyroid')
outfile.write('\n')



for codon in codon_dictionary:
 outfile.write(str(codon))
 outfile.write('\t')
 outfile.write(str(codon_amino[codon]))
 outfile.write('\t')
 for average in range(0,len(codon_dictionary[codon])):
  outfile.write(str(codon_dictionary[codon][average]))
  outfile.write('\t')
 outfile.write('\n')
 
outfile.close()