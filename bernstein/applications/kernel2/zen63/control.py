from pathlib import Path
s=Path('kernel2.cpp').read_text().replace('(Search*)aligned_alloc(64, sizeof(Search))','new Search{}')
fast=Path('zen63/bin/fast.cpp').read_text()
a='    int choose(int r) const {'
b='    // r rows imposed, test failed:'
print('#include <immintrin.h>\n#define POLICY 5\n'+s[:s.index(a)]+fast[fast.index(a):fast.index(b)]+s[s.index(b):])
