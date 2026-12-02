"""Independent direct difference checks on the six angular models."""

from itertools import combinations, product


MODELS = [
    [(0,0),(1,0),(0,1),(0,0),(1,0),(0,1)],
    [(0,0),(1,0),(0,1),(0,0),(1,1),(1,1)],
    [(0,0),(1,0),(0,1),(1,1),(2,0),(2,1)],
    [(0,0),(1,0),(0,1),(2,0),(3,0),(1,1)],
    [(0,0),(1,0),(0,1),(1,1),(1,2),(2,1)],
    [(0,0),(0,1),(1,1),(2,1),(3,1),(3,2)],
]


def direct_differences(sites, modulus):
    return {(x-u,y-v,(a-b) % modulus)
            for x,y,a in sites for u,v,b in sites}


def chord_count(differences, modulus):
    return len({min((x,y,a),(-x,-y,-a % modulus)) for x,y,a in differences}) - 1


def local_lifts():
    cases = 0
    for model, points in enumerate(MODELS):
        for modulus in range(1,13):
            half = modulus // 2
            expected = {(0,0,0)} if model >= 2 else set()
            if modulus % 2 == 0:
                if model == 0:
                    expected = {(half,half,half)}
                if model == 1:
                    expected = {(half,0,half),(half,half,0)}
            found = set()
            for extra in product(range(modulus),repeat=3):
                offsets = (0,0,0) + extra
                sites = [(x,y,a) for (x,y),a in zip(points,offsets)]
                cases += 1
                if len(set(sites)) == 6 and chord_count(
                    direct_differences(sites,modulus), modulus
                ) <= 8:
                    found.add(extra)
            assert found == expected, (model, modulus, found, expected)
    print(f"{cases} cyclic-fiber assignments checked for orders 1 through 12.")


def witnesses():
    # Coprime denominators separate every small difference of these six models.
    modulus = 2*31*37
    for model, points in enumerate(MODELS):
        offsets = [(0,0,0,1,1,1),(0,0,0,1,0,1)][model] if model < 2 else (0,)*6
        sites = [(2*37*x + 2*31*y + modulus//2*a) % modulus
                 for (x,y),a in zip(points,offsets)]
        assert len(set(sites)) == 6
        delta = {(x-y) % modulus for x in sites for y in sites}
        count = len({min(d,(-d) % modulus) for d in delta})-1
        assert (len(delta),count) == [(14,7),(16,8),(15,7),(17,8),(17,8),(17,8)][model]
        # A full set of rational row pivots for the angular equalities.
        pair_coeffs = {}
        rows = []
        for i,j in product(range(6),repeat=2):
            value = (sites[j]-sites[i]) % modulus
            row = tuple(int(a == j)-int(a == i) for a in range(1,6))
            rep = pair_coeffs.setdefault(value,row)
            rows.append(tuple(x-y for x,y in zip(row,rep)))
        # Prove rank exactly 3: model coordinate directions are independent and
        # annihilate the rows; a nonzero 3x3 minor gives the reverse bound.
        for coordinate in range(2):
            tangent = [p[coordinate]-points[0][coordinate] for p in points[1:]]
            assert all(sum(a*b for a,b in zip(row,tangent)) == 0 for row in rows)
        distinct_rows = set(rows)-{(0,)*5}
        assert any(
            u[i]*(v[j]*w[k]-v[k]*w[j])
            - u[j]*(v[i]*w[k]-v[k]*w[i])
            + u[k]*(v[i]*w[j]-v[j]*w[i])
            for u,v,w in combinations(distinct_rows,3) for i,j,k in combinations(range(5),3)
        )
    print("Six exact angle witnesses each have tangent dimension two.")


if __name__ == "__main__":
    local_lifts()
    witnesses()
