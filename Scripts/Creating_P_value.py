import statistics
import scipy.stats
import numpy
scipy.stats

shuffle_codon_file = open('./thyroid_tissue/thyroid_isoform_codon_table_shuffle_compiled.txt','r')

codon_list = []
aa_list = []
first_list = []
second_list = []
third_list = []
fourth_list = []
fifth_list = []
sixth_list = []
seventh_list = []
eighth_list = []
ninth_list = []
tenth_list = []

codon_aa = {}

for line in shuffle_codon_file:
 codon_freqs = line.strip().split('\t')
 
 codon_list.append(codon_freqs[0])
 aa_list.append(codon_freqs[1])
 first_list.append(float(codon_freqs[2]))
 second_list.append(float(codon_freqs[3]))
 third_list.append(float(codon_freqs[4]))
 fourth_list.append(float(codon_freqs[5]))
 fifth_list.append(float(codon_freqs[6]))
 sixth_list.append(float(codon_freqs[7]))
 seventh_list.append(float(codon_freqs[8]))
 eighth_list.append(float(codon_freqs[9]))
 ninth_list.append(float(codon_freqs[10]))
 tenth_list.append(float(codon_freqs[11]))
 codon_aa[codon_freqs[0]] = codon_freqs[1]


codon_shuffle_dif = {}
for i in range(len(codon_list)):
    codon_shuffle_dif[codon_list[i]] = [float(first_list[i]),float(second_list[i]),float(third_list[i]),float(fourth_list[i]),float(fifth_list[i]),float(sixth_list[i]),float(seventh_list[i]),float(eighth_list[i]),float(ninth_list[i]),float(tenth_list[i])]
 
codon_means = {}
codon_sd = {}    
for codon in codon_shuffle_dif:
    codon_means[codon] = (sum(codon_shuffle_dif[codon])/len(codon_shuffle_dif[codon]))
    #print(len(codon_shuffle_dif[codon]))
    codon_sd[codon] = statistics.pstdev(codon_shuffle_dif[codon])
    #print(statistics.pstdev(codon_shuffle_dif[codon]))
original = open('./thyroid_tissue/thyroid_isoform_codon_table(original).txt','r')

original_diff = {}

for original_line in original:
 orig = original_line.strip().split('\t')
 original_diff[orig[0]] = float(orig[2])


z_score_list = {}
diff_list = {}
delta_list = {} #This will find the difference between the original frequency and the shuffled frequency, and if the value is negative then it means that the codon is more frequent in lower occurring transcript. 
for z in original_diff:
    if codon_sd[z] == 0:
        pass
    else:
        z_score = (original_diff[z] - codon_means[z])/codon_sd[z]
        z_score_list[z] = z_score
        diff_list[z] = original_diff[z]
        delta_list[z] = original_diff[z] - codon_means[z]

p_value_list = {}    
for p in z_score_list.keys():
    p_value = scipy.stats.norm.sf(abs(z_score_list[p]))*2
    p_value_list[p] = p_value
    
outPfile = open('thyroid_codon_pvalues.txt','w')

for value in p_value_list.keys():
    outPfile.write(value)
    outPfile.write('\t')
    outPfile.write(codon_aa[value])
    outPfile.write('\t')
    outPfile.write(str(diff_list[value]))
    outPfile.write('\t')
    outPfile.write(str(p_value_list[value]))
    outPfile.write('\t')
    outPfile.write(str(delta_list[value]))
    outPfile.write('\n')
    
outPfile.close()

