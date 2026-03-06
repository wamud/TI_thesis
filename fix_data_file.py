input_file = "Results/data/combine_d3rotated_17q_p0.0000_theta0.250π_phi0.000π_sweeps3.dat"
output_file = "Results/data/data_fixed.dat"

with open(input_file, "r", encoding="utf-8") as infile, open(output_file, "w", encoding="utf-8") as outfile:
    lines = infile.readlines()
    nonblank_count = 0

    for idx, line in enumerate(lines):
        outfile.write(line)

        if line.strip() == "":  # ligne déjà vide → on réinitialise le compteur
            nonblank_count = 0
            continue

        nonblank_count += 1
        if nonblank_count == 10:
            # Si la prochaine ligne n'est pas déjà vide, on insère une ligne vide
            next_is_blank = (idx + 1 < len(lines)) and (lines[idx + 1].strip() == "")
            if not next_is_blank:
                outfile.write("\n")
            nonblank_count = 0
