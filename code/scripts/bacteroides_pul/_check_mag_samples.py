mags = open('analyses/bacteroides_pul/isabl1_nc_mags.txt').read().splitlines()
samples_txt = set(open('misc_files/bacteroides_pul/isabl1_samples.txt').read().splitlines())

print("isabl1_samples.txt unique entries:", len(samples_txt))
print("isabl1_nc_mags.txt entries:", len(mags))

# All distinct first-field prefixes
prefixes = {}
for mag in mags:
    p = mag.split('_')[0]
    prefixes[p] = prefixes.get(p, 0) + 1
top = sorted(prefixes.items(), key=lambda x: -x[1])[:10]
print("\nTop prefix types (first field):", top)

# Strategy: for each MAG, the source sample is the last _ field of the prefix
# (everything before {clusterLabel}_{binNum}).
# Validate: that derived sample must be in samples_txt.
matched = set()
unmatched = []
for mag in mags:
    parts = mag.rsplit('_', 2)
    if len(parts) == 3 and parts[2].isdigit():
        candidate = parts[0]
        sample_id = candidate.rsplit('_', 1)[-1]
        if sample_id in samples_txt:
            matched.add(sample_id)
        else:
            unmatched.append((mag, sample_id))
    else:
        unmatched.append((mag, "UNPARSE"))

print("\nSamples matched to samples_txt:", len(matched))
print("MAGs with unmatched sample:", len(unmatched))
if unmatched:
    print("Unmatched examples:")
    for m in unmatched[:10]:
        print(" ", m)
