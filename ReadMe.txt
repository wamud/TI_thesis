Run ./RUN_RABI.bash from the terminal (can modify which distance module you want to run within the file)

Run combine.py on the distance and p values it generated in Results/data

Next run FULLRABI_v5.2 to process the file 

Each step requires editing the files at the top to refer to the distance you chose (and unrotated or rotated, num_sweeps, theta, phi etc.)
Note number of post-selected runs is how many made it through (no detections). The number plotted might be less as the 'cutoffcount' in FULLRABI_v5.2py will only plot logical thetas that had data points landing in them at or above cutoff count.