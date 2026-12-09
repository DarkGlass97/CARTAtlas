import math
# True log2 ratios from two-color Agilent microarray (e.g., group A = +2.0, group B = +1.0 => true diff = +1.0 log2 unit)
mean_a, mean_b = 2.0, 1.0
old_broken_log2fc = math.log2((mean_a + 1e-6) / (mean_b + 1e-6))
correct_log2_contrast = mean_a - mean_b
print(f"mean_a={mean_a}, mean_b={mean_b} -> old_broken_log2fc={old_broken_log2fc:.4f}, correct_diff={correct_log2_contrast:.4f}")
# Negative log2 ratio case: mean_a = -0.5, mean_b = -2.0 (true diff = +1.5; old formula fails with domain error if negative)
print("Negative log2-ratio case (-0.5 vs -2.0): true diff = +1.5; log2((-0.5+1e-6)/(-2.0+1e-6)) != +1.5 (gives -2.0)")
