"""Independent direct modular determinant comparisons without SymPy."""
from itertools import permutations
from pathlib import Path
import json


def noncrossing(pi):
    pairs = [sorted((2*i, 2*j+1)) for i, j in enumerate(pi)]
    return all(not (a<c<b<d) for a,b in pairs for c,d in pairs)


def entry(a, b, values):
    relative = [a.index(j) for j in b]
    unseen = set(range(len(a)))
    result = 1
    while unseen:
        j = next(iter(unseen))
        length = 0
        while j in unseen:
            unseen.remove(j)
            j = relative[j]
            length += 1
        result *= values[length]
    return result


def determinant(matrix, p):
    product = 1
    n = len(matrix)
    for j in range(n):
        i = next((i for i in range(j,n) if matrix[i][j]%p), None)
        if i is None:
            return 0
        if i != j:
            matrix[i], matrix[j] = matrix[j], matrix[i]
            product = -product
        pivot = matrix[j][j] % p
        product = product * pivot % p
        inverse = pow(pivot,-1,p)
        for i in range(j+1,n):
            ratio = matrix[i][j]*inverse % p
            for h in range(j+1,n):
                matrix[i][h] = (matrix[i][h] - ratio*matrix[j][h])%p
    return product


def main():
    base = Path(__file__).parent
    factors = json.loads((base/'specialization-2-3-5-7-11.json').read_text())
    permutations6 = [a for a in permutations(range(6)) if noncrossing(a)]
    assert len(permutations6) == 132
    for p,t in [(1009,19),(1013,23),(1019,41)]:
        values = [1,t,2,3,5,7,11]
        matrix = [[entry(a,b,values)%p for a in permutations6] for b in permutations6]
        actual = determinant(matrix,p)
        expected = 1
        for key, polynomial in factors.items():
            order = int(key.split(',')[0])
            value = sum(c*pow(t,k,p) for k,c in enumerate(polynomial))%p
            expected = expected * value**(1 if order <= 2 else 2) %p
        assert actual == expected and actual
        print(f'p={p}, t={t}: direct 132x132 determinant and eight-factor product = {actual}')


if __name__ == '__main__':
    main()
