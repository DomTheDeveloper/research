"""Degree 23, direct integer sign tests. No third-party packages."""
from degrees import check, det

# Lexicographic positive triples p_1 <= p_2. Bit zero is the first triple.
WORD = 0x103ebdfee7dfff0dffdc0ff0f3ff47b
# For each first coordinate i, bit j-1 chooses (i,j,23-i-j).
ROWS = [165111,295999,116287,47599,131071,56959,20471,13011,5468,3060,
        372,313,90,127,52,59,15,5,3,0,0]


def grid():
    return [(i,j,23-i-j) for i in range(1,22) for j in range(1,23-i)]


def reflected():
    reps = [p for p in grid() if p[0] <= p[1]]
    check(WORD.bit_length() <= len(reps))
    P = [p for k,p in enumerate(reps) if WORD >> k & 1]
    Q = [p for p in P if p[0] < p[1]]
    check((len(P),len(Q)) == (85,76))
    def block(nodes, sign):
        return [[(x**i*y**j + (sign*x**j*y**i if i!=j else 0))*z**k
                 for i,j,k in nodes] for x,y,z in nodes]
    a,b = det(block(P,1)),det(block(Q,-1))
    check(a < 0 < b)
    check((a%1000003,b%1000003) == (644305,166807))
    print("Reflection blocks, signed bit lengths", -a.bit_length(),b.bit_length())
    print("Reflection determinant, order",len(P)+len(Q),"negative")
    return a*b


def smaller():
    check(len(ROWS)==21 and all(0<=w<2**(22-i) for i,w in enumerate(ROWS,1)))
    P=[p for p in grid() if ROWS[p[0]-1]>>(p[1]-1)&1]
    check(len(P)==144)
    return P


def main():
    reflected()
    P = smaller()
    # Remove the positive factor xyz from each row before elimination.
    D = det([[x**(i-1)*y**(j-1)*z**(k-1) for i,j,k in P] for x,y,z in P])
    for x,y,z in P:
        D *= x*y*z
    check(D < 0 and D % 1000000007 == 853532841)
    check(10**2966 <= -D < 10**2967)
    print("Asymmetric determinant, order 144, negative, 2967 digits, residue",D%1000000007)
    print("PASS")


if __name__ == "__main__":
    main()
