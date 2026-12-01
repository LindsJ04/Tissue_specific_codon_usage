import math
import matplotlib.pyplot as plt

codon_p_values = open('brain_codon_pvalues.txt','r') #the p-value txt also has frequency with it. 
compared_p_values = open('lung_codon_pvalues.txt','r') #the p-value txt also has frequency with it.

codon_freq_dict = {} #the codon is the key, and the codon local freq is the value
codon_pvalue_dict = {} #codon is the key and the p-value is the value
codon_delta_dict = {}
codon_amino_acid = {}

compared_pvalue_dict = {} #this dictionary holds the comparing p-values for the codons that will be on the y-axis. Tissue vs Tissue p-values
compared_freq_dict = {}
compared_delta_dict = {}
compared_amino_acid = {}

for line in codon_p_values:
 codon_info = line.strip().split('\t') #splitting the line up into a list to more easily find the info we want
 
 codon_freq_dict[codon_info[0]] = float(codon_info[2]) 
 codon_pvalue_dict[codon_info[0]] = float(codon_info[3])
 codon_delta_dict[codon_info[0]] = float(codon_info[4])
 #codon_amino_acid_freq[codon_info[0]] = float(codon_info[1])
 
#################################################################################################################### 
for info in compared_p_values:
 compared_info = info.strip().split('\t') #splitting the line up into a list to more easily find the info we want
 
 compared_pvalue_dict[compared_info[0]] = float(compared_info[3]) 
 compared_freq_dict[compared_info[0]] = float(compared_info[2])
 compared_delta_dict[compared_info[0]] = float(compared_info[4])
 #compared_amino_acid_freq[compared_info[0]] = float(compared_info[1])
 
#################################################################################################################### 
codon_labels = []
sig_codon_labels = []

x_axis_1 = [] #This will be used for the x-axis in the scatter plot of the plot that doesn't have significant p-values
y_axis_1 = [] #This wil be used for the y-axis in the scatter plot of the plot that doesn't have significant p-values

x_axis_2 = [] #This will be used for the x-axis in the scatter plot of the plot that DOES have significant p-values
y_axis_2 = [] #This will be used for the y-axis in the scatter plot of the plot that DOES have significant p-values

codon_freq_x_axis = []
codon_freq_y_axis = []

codon_pvalue_x_axis = []
codon_pvalue_y_axis = []

codon_delta_x_axis = []
codon_delta_y_axis = []

for codon in codon_freq_dict: #We're using this for loop to make sure we call the info from two dicts with the same key.
 p_cut_off = 0.05/64 #We divide the 0.05 by 64 because we were only using 64 codons and not the regular 100
 if codon_pvalue_dict[codon] > p_cut_off:
  x_axis_1.append(codon_freq_dict[codon]) #The x-axis will be the freq at which the codon occurs for its amino acid
  #p_value_log_1 = math.log(codon_pvalue_dict[codon],10) #We're going to log(p_value) with a base of 10 to normalize the range?
  y_axis_1.append(compared_freq_dict[codon]) #The y-axis will be the log of the p-value that are not significant.
  #print(codon_pvalue_dict[codon])
  #print(p_value_log_1)

 if codon_pvalue_dict[codon] < p_cut_off:
  sig_codon_labels.append(codon)
  sig_x_pvalue_log = math.log10(codon_pvalue_dict[codon]) * (-1)
  sig_x_pvalue_log_2 = math.log10(sig_x_pvalue_log)
  x_axis_2.append(sig_x_pvalue_log_2) #The x-axis will be the freq at which the codon occurs for its amino acid
  sig_y_pvalue_log = math.log10(compared_pvalue_dict[codon]) * (-1) #We're going to log(p_value) with a base of 10 to normalize the range?
  sig_y_pvalue_log_2 = math.log10(sig_y_pvalue_log)
  y_axis_2.append(sig_y_pvalue_log_2) #The y-axis will be the log of the significant p-value
  
  
  #print(codon_pvalue_dict[codon])
  #print(p_value_log_2)
  
 #comparing freq vs freq
 codon_freq_x_axis.append(codon_freq_dict[codon]) #brain codon freq
 codon_freq_y_axis.append(compared_freq_dict[codon]) #lung codon freq
 
 x_logged_pvalue = (math.log10(codon_pvalue_dict[codon])) *(-1)
 y_logged_pvalue = (math.log10(compared_pvalue_dict[codon])) *(-1)
 x_logged_pvalue_2 = (math.log10(x_logged_pvalue))
 y_logged_pvalue_2 = (math.log10(y_logged_pvalue))
 codon_pvalue_x_axis.append(x_logged_pvalue_2) #brain codon p-value 
 codon_pvalue_y_axis.append(y_logged_pvalue_2) #lung codon p-value 
 
 codon_labels.append(codon)
 codon_delta_x_axis.append(codon_delta_dict[codon])
 codon_delta_y_axis.append(compared_delta_dict[codon])
####################################################################################################################   
#Creating the scatter plot. 

#plt.scatter(codon_delta_x_axis, codon_delta_y_axis,c='black')

plt.scatter(codon_pvalue_x_axis, codon_pvalue_y_axis,c='black')

plt.xlabel("Brain Codon P-Value")
plt.ylabel("Lung Codon P-Value")

for i, label in enumerate(codon_labels):
    plt.annotate(label, (codon_pvalue_x_axis[i], codon_pvalue_y_axis[i]))

plt.savefig('brain_vs_lung_codon_pvalue.png')

plt.show()