"""High-order columnar cold start for model.py L .16 1, even L>=4."""
import random, sys
L,beta,seed=map(int,sys.argv[1:])
assert L>=4 and L%2==0
rng=random.Random(seed)
# Three displacements per endpoint in first-seen order -1,+1,2 mod 4.
# Triplet -1 -> upper zero -> +1 -> upper zero -> -1.
# The two monomers are flipped once each on the way up and down.
words=[]
for i in range(0,L*L,2):
    w=[]
    for _ in range(round(beta/3)):
        a,b=rng.sample([0,3],2)
        c,d=rng.sample([0,3],2)
        w.extend([12*i+a+2,12*i+b+1,12*i+c,12*i+d+2])
    words.append(w)
slots=[j for j,w in enumerate(words) for _ in w]
rng.shuffle(slots)
for w in words: w.reverse()
print(*(words[j].pop() for j in slots))
