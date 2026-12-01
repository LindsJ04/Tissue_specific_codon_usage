import numpy as np
import matplotlib.pylab as plt
import pandas as pd
 
# 2. Generate a 10x10 random integer matrix
data = pd.read_csv('kl_heatmap_info.txt')
#print("Our dataset is : ",data)
 
# 3. Plot the heatmap
plt.subplot(2,2,1)
plt.pcolormesh(data, cmap = 'rainbow')
#plt.title( "HeatMap using Seaborn Method" )
plt.show()