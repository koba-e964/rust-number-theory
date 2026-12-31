# https://docs.google.com/spreadsheets/d/15W5hXzsUHIuuqXMquTc0DDoLnLf2FXzjISbO1sqhqVE/edit?gid=0#gid=0
N = 2047
M = 64

A = matrix(GF(2), 12, 6 + 5 + 2, [
    [1, 0, 0, 0, 0, 0,  0, 0, 0, 0, 0,  0, 0],
    [0, 0, 0, 1, 0, 0,  0, 1, 1, 0, 0,  1, 0],
    [0, 0, 0, 0, 0, 0,  1, 0, 0, 0, 0,  0, 0],
    [0, 0, 1, 0, 0, 1,  0, 0, 0, 0, 0,  1, 0],
    [1, 1, 0, 0, 1, 0,  1, 0, 0, 0, 0,  1, 0],
    [1, 0, 1, 1, 0, 0,  1, 0, 0, 0, 1,  0, 0],
    [0, 1, 0, 0, 0, 0,  0, 0, 1, 1, 0,  0, 0],
    [0, 0, 0, 1, 0, 0,  0, 0, 0, 0, 0,  1, 0],
    [0, 1, 1, 0, 0, 0,  1, 1, 0, 0, 0,  1, 0],
    [1, 1, 0, 0, 0, 0,  1, 0, 0, 0, 0,  0, 1],
    [0, 0, 1, 0, 0, 0,  0, 0, 0, 0, 0,  1, 1],
    [0, 0, 0, 0, 1, 0,  1, 0, 1, 0, 1,  1, 0],
])
ker = A.left_kernel()
print(ker)

R.<x> = QQ[]
K.<a> = NumberField(x^2-2)

numbers_znz = [2, 7, 64, 65, 66, 70, 75, 63, 60, 54, 125, 176]
numbers_ok = [2, 7, a, a+1, a+2, a+6, a+11, a-1, a-4, a-10, 2*a-3, 3*a-16]

for vec in ker:
    znz_prod = 1
    ok_prod = K(1)
    for i in range(len(vec)):
        if vec[i] == 1:
            znz_prod *= numbers_znz[i]
            ok_prod *= numbers_ok[i]
    print(znz_prod, ok_prod)
    znz_sqrt = sqrt(znz_prod)
    ok_sqrt = sqrt(ok_prod)
    print(znz_sqrt, ok_sqrt)
    ok_mapped = (ok_sqrt[0] + ok_sqrt[1] * M) % N
    g = gcd(N, znz_sqrt - ok_mapped)
    print("factor =", g)
