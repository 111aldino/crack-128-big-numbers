# Crack 128 Big Numbers: Fastest Python Factorer

Entry untuk bounty Make Fun **"Crack 128 Big Numbers: Fastest Python Factorer"**
(slug `u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb`),
reward **$2** (top 3: $1 / $0.60 / $0.40), deadline **19 Des 2026 08:00 WIB**.

## Entry ini apa

`main.py` (Python 3.13, stdlib saja) memfaktorkan sampai 128 integer
`2 <= X <= 2^62 - 1` per test: membaca satu-satunya file `/input/<id>.in`
(baris pertama N, lalu N baris X) dan menulis `/output/<id>.out` berisi
faktor prima tiap X, urut non-decreasing, dengan multiplisitas, dipisah
spasi tunggal. Skor bounty: lolos semua hidden test, lalu CPU time
terendah yang menang (cap 0,75 detik wall per test termasuk startup).

Algoritma per angka (rekursif pada kofaktor, hasil di-cache untuk duplikat):

1. Strip faktor prima < 1000 lewat satu `gcd` terhadap primorial-nya,
   lalu ekstrak hanya prima yang benar-benar membagi angka itu.
2. Cek perfect power (isqrt untuk kuadrat, cube root float yang
   diverifikasi eksak) supaya prime powers tidak masuk Pollard rho.
3. Miller-Rabin deterministik: base prima kecil di bawah threshold
   terbukti, set 7 base terbukti untuk < 2^64 di atasnya (aman terhadap
   strong pseudoprime & Carmichael).
4. Split faktor < 10000 lewat satu `gcd` terhadap primorial(10000).
5. Untuk komposit keras tersisa: Pollard p-1 bertahap (B=1000 → 5000 →
   20000, tiap stage satu `pow` C dengan eksponen lcm(1..B)) diselingi
   burst Pollard-Brent rho yang bisa dilanjutkan (batched gcd tiap
   64 langkah), sehingga faktor medium jatuh ke rho dan faktor besar
   sering ketemu p-1 duluan.

Konstanta matematika (primorial/lcm) ditanam sebagai hex supaya startup
mendekati nol. Output deterministik: dua run menghasilkan byte identik.

## Cara jalanin

Di grader: `python3 -P -s main.py` dengan file test di `/input/<id>.in`;
hasil ditulis ke `/output/<id>.out`.

Lokal (simulasi grader):

```sh
mkdir -p /input /output
printf '3\n360\n999999937\n1000000016000000063\n' > /input/ex.in
python3 -P -s main.py
cat /output/ex.out
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```
