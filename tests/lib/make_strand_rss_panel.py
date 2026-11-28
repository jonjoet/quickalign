"""Write matched coordinate-sorted SAMs with R1-first or equal-start, R2-first pairs."""
import sys

count = int(sys.argv[1])
stress = sys.argv[2] == "stress"
print("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:plasmid\tLN:12447")
first = 21 if stress else 1
read = f"{'A' * 150}\t{'F' * 150}"
r1 = f"99\tplasmid\t{first}\t60\t150M\t=\t21\t170\t{read}"
r2 = f"147\tplasmid\t21\t60\t150M\t=\t{first}\t-170\t{read}"
for row in (r2, r1) if stress else (r1, r2):
    for i in range(count):
        print(f"x{i}\t{row}")
