#!/bin/bash

# p (physical error rate) values:
p_values=(0 0.0005 0.001 0.002 0.003 0.004 0.005 0.006 0.007 0.008 0.009 0.01 0.02)


for p in "${p_values[@]}"; do


	echo "Running p = $p d3 rotated rabi simulations..."

	for i in $(seq 0 59); do
   	 ./d3rotated_rabi 0.25 0 $p 3 3 500000 &
	done

	wait

	echo "Finished an instance"

done

echo "Done"
