#!/bin/zsh
# Combine all l=38 case outputs, reduce to equivalence classes (canon.py), verify each
# representative (verify.py), and compare to the first run's classes38.txt.
cd ~/workspace/research/legendre38/census-independent
cat c38/case_*.txt > m38_all.txt
echo "raw pairs (my normalization): $(grep -c PAIR m38_all.txt)"
python3 ../src/canon.py m38_all.txt > classes38_indep.txt
echo "inequivalent classes (canon.py): $(wc -l < classes38_indep.txt)"
echo "--- verify each representative ---"
n=0
while read A B; do
  n=$((n+1))
  if python3 ../verify.py "$A" "$B" >/dev/null 2>&1; then echo "class $n: PASS"; else echo "class $n: FAIL"; fi
done < classes38_indep.txt
echo "--- compare to first run classes38.txt (canonicalized) ---"
if diff <(python3 ../src/canon.py classes38_indep.txt | sort) <(python3 ../src/canon.py ../classes38.txt | sort) >/dev/null; then
  echo "IDENTICAL to first-run classes38.txt"
else
  echo "DIFFERS from first-run classes38.txt"; echo "mine:"; python3 ../src/canon.py classes38_indep.txt | sort; echo "theirs:"; python3 ../src/canon.py ../classes38.txt | sort
fi
