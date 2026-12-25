git clone https://github.com/google/gemmlowp   (tested at commit 16e8662)
g++ -O2 -I gemmlowp verify.cpp -o verify && ./verify            # Theorems 1, 2; Table I
g++ -O2 -I gemmlowp range_sweep.cpp -o sweep && ./sweep         # Table II
python3 network_check.py                                        # network check (numpy, scikit-learn 1.9.1)
