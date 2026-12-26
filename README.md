# lowautocorr-lab

Dãy nhị phân ±1 độ dài N: tự tương quan phi chu kỳ
C_k = Σ_i a_i·a_{i+k} (k = 1..N−1), năng lượng E = Σ_k C_k².
Bài toán LABS (low autocorrelation binary sequences) tối thiểu hoá E,
tương đương tối đa hoá merit factor N²/(2E). Lab này đo ở quy mô kiểm
chứng được — census đầy đủ tới N=20, branch-and-bound tự cài chứng
minh tối ưu tới N=24, census cực tiểu địa phương, mô-men exact của dãy
ngẫu nhiên, các dựng cổ điển — bằng số học nguyên/`Fraction` exact,
thư viện chuẩn thuần.

Nguồn cảm hứng: Tristan Hearn, *Branch and bound with dual
certificates for low autocorrelation binary sequences, with the
optimal sequences of lengths 67-71*, arXiv:2612.40087 (nộp
23/12/2026). Lab chỉ đọc abstract; không tái lập cận chứng chỉ đối
ngẫu (dual certificates), thời gian GPU ~1,53^N, số node ~1,73^N của
tìm kiếm trước, hay tối ưu độ dài 67–71 của tác giả. Hình thức hoá,
cận và số liệu dưới đây là của lab.

## Hình thức hoá

C_k cùng tính chẵn lẻ với N−k, nên C_k² ≥ 1 khi N−k lẻ: có đúng
⌊N/2⌋ shift như vậy, thành cận chẵn lẻ E ≥ ⌊N/2⌋, đạt được đúng khi
mọi |C_k| ≤ 1 (kiểu Barker). Đồng dư năng lượng: C_k lẻ đóng góp
1 mod 4, C_k chẵn đóng góp 0 mod 4, nên **E mod 4 = ⌊N/2⌋ mod 4 bị ép
hoàn toàn**. Mod 8: E = ⌊N/2⌋ + 4t (mod 8) với
t = #{k : C_k ≡ 2 mod 4}; khi N = 2m, m lẻ, t mod 2 cũng bị ép (tổng
C_k theo k chẵn bằng ((tổng vị trí chẵn)² + (tổng vị trí lẻ)² − N)/2,
hai tổng vị trí đều lẻ), nên E mod 8 là một giá trị duy nhất; các N
còn lại cả hai dư đều xuất hiện. Branch-and-bound của lab: gán vị trí
từ hai đầu vào (a_0 = +1 cố định khử đối xứng lật dấu), mỗi shift k
theo dõi tổng từng phần trên các cặp đã gán đủ hai đầu + số cặp còn
tự do, cận dưới C_k² là bình phương nhỏ nhất còn đạt được với đúng
chẵn lẻ; cộng các cận rồi làm tròn lên dư khả thi mod 8.

## Phát hiện chính

1. **Đồng dư mod 8 chỉ "cắn" khi N ≡ 2 (mod 4).** Census N=2..16 khớp
   công thức dư mọi N: N ≡ 2 (mod 4) cho một dư duy nhất (N=6: 7,
   N=10: 5, N=14: 3), còn lại luôn là một cặp cách nhau 4. Hệ quả đo
   được trong branch-and-bound: làm tròn mod 8 cắt node 22.660 →
   12.640 tại N=18 (−44%) và 334.640 → 226.148 tại N=22 (−32%),
   nhưng **không đổi một node nào** tại N=20, 24 — vì cận từng shift
   đã mã hoá sẵn đồng dư mod 4 (C_k lẻ cho bình phương lẻ, C_k chẵn
   cho bội của 4), và khi dư mod 8 là một cặp thì cận tự động rơi vào
   cặp đó. Đây là bản thu nhỏ kiểm chứng được của "congruences modulo
   4 and 8" trong abstract.
2. **Thứ tự gán hai đầu thắng thứ tự tuần tự 4–5 lần node.** N=18:
   12.640 so 64.560 node; N=20: 42.212 so 233.384; N=22: 226.148 so
   936.704. Gán hai đầu xác định sớm các shift lớn (ít cặp, cận chặt
   ngay). Ngược lại cận chỉ-chẵn-lẻ (hằng số ⌊N/2⌋) không cắt được
   gì: N=16 duyệt đủ 65.536 node của cây đầy đủ, so 11.276 node của
   cận từng phần.
3. **Chứng minh tối ưu tới N=24, nhưng độ khó nhảy theo N chứ không
   trơn.** Node chứng minh (incumbent từ heuristic/census):
   N=14: 1.596, 16: 11.276, 18: 12.640, 20: 42.212, 22: 226.148,
   24: 669.378 (8,0% của 2^23 vét cạn; incumbent local search 52,
   branch-and-bound tự tìm và chứng minh 36). Tăng trưởng mỗi bước
   +2 dao động 1,12× (16→18, E_min dễ) tới 5,36× (20→22, E_min=39
   cao bất thường) — ở quy mô này "hệ số tăng trưởng mỗi N" là số
   liệu của từng độ dài, chưa phải hằng số tiệm cận như 1,53^N của
   tác giả ở N=52..66.
4. **Census tối ưu N=2..20: merit factor đỉnh ở độ dài Barker.**
   E_min lần lượt 1,1,2,2,7,3,8,12,13,5,10,6,19,15,24,32,25,29,26.
   Chỉ N ∈ {2,3,4,5,7,11,13} đạt cận chẵn lẻ; N=6 đã hụt (7 so 3),
   N=17 hụt gấp 4 lần cận (32 so 8, merit 4,52) trong khi N=13 merit
   14,08 và N=20 merit 7,69. Số dãy tối ưu (a_0=+1) rất ít: N=20 chỉ
   4, N=19 chỉ 4, nhiều nhất là N=14 với 36.
5. **Heuristic yếu một cách đáng ngạc nhiên.** First-improvement từ
   khởi tạo ngẫu nhiên, 200 lần chạy: chạm tối ưu 8/200 (N=16),
   4/200 (18), 1/200 (20), 2/200 (22), 0/200 (24, tốt nhất 48 so tối
   ưu 36, trung bình 86,8). Annealing 60.000 bước/lần, 5 lần: N=20
   tốt nhất 38 (tối ưu 26), N=24 tốt nhất 56 (tối ưu 36) — annealing
   thắng trung bình của local search nhưng thua best-of-200 của nó.
   Ở N=32/48 annealing cho merit 5,12/4,30, vẫn dưới merit tối ưu
   N=20 là 7,69.
6. **Cảnh quan cực tiểu địa phương thưa và lượng tử hoá.** Census mọi
   dãy: N=14 có 736/16.384 cực tiểu địa phương một-lật (4,49%), năng
   lượng chỉ nhận 6 giá trị {19,27,35,43,51,59} — cách nhau đúng 8,
   hệ quả trực tiếp của dư mod 8 bị ép; cực tiểu toàn cục chiếm
   72/736. N=16: 1.352/65.536 (2,06%), 10 mức năng lượng bước 4.
7. **Dãy ngẫu nhiên xa tối ưu nhưng không xa theo độ lệch chuẩn.**
   Mô-men exact (đếm bộ bốn chỉ số, đối chiếu census): E[E] =
   N(N−1)/2, Var tại N=12/16/20/24 là 1.640/4.256/8.760/15.664.
   E_min chỉ bằng 13–20% trung bình ngẫu nhiên, nhưng chỉ cách
   1,38–1,92 độ lệch chuẩn — đuôi trái của phân phối năng lượng rất
   nặng so với Gaussian cùng mô-men.
8. **Dựng cổ điển thua xa tối ưu, trừ Barker.** Legendre (thặng dư bậc
   hai) merit chỉ 1,34–1,75 tại p=11..31 (p=13: E=62 so tối ưu 6).
   Rudin–Shapiro merit tiến về ~3 (N=256: 3,012) — tốt hơn Legendre
   nhưng vẫn dưới merit tối ưu của N=20. Barker 13 đạt cận chẵn lẻ
   exact, merit 14,08.
9. **Tối ưu năng lượng ≠ tối ưu đỉnh sidelobe, nhưng chỉ đôi khi.**
   Census: N=16 dãy tối ưu năng lượng (E=24) có max|C_k|=3, trong khi
   đỉnh 2 đạt được ở E=28; N=14 và N=18 không có đánh đổi (tối ưu
   năng lượng đã có đỉnh 2). Cấu trúc tối ưu: tổng Σa_i không cần
   cân bằng (N=13 mọi tối ưu có tổng 5, N=20 có tổng 6), số run
   quanh N/2, đỉnh sidelobe tối ưu là 2 hoặc 3 từ N=14 trở đi.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 26 test
python3 -m benchmarks.bench                # 10 bảng, ~67 giây
```

## Giới hạn

Chỉ đọc abstract của bài báo gốc: cận chứng chỉ đối ngẫu, cách chọn
hệ số nhân, thời gian GPU và tối ưu 67–71 không được tái lập hay kiểm
chứng. Branch-and-bound ở đây là cận tự tương quan từng phần đơn giản
hơn nhiều, chứng minh tới N=24 bằng Python thuần; hệ số tăng trưởng
node ở N ≤ 24 không suy ra được hằng số tiệm cận. Census đầy đủ tới
N=20 (2^19 dãy), cực tiểu địa phương tới N=16. Công thức dư mod 8
được chứng minh cho trường hợp N ≡ 2 (mod 4) và census-kiểm chứng
tới N=16 cho các trường hợp còn lại.

## English summary

Exact small-scale lab for low autocorrelation binary sequences:
full census of optima to N=20, a home-grown branch-and-bound
(partial-autocorrelation lower bounds plus energy congruences mod 4
and 8) proving optima to N=24, local-minima landscape census, exact
random-sequence moments, and classical constructions (Barker,
Legendre, Rudin–Shapiro). Key findings: the mod-8 congruence only
prunes when N = 2 mod 4 (the mod-4 congruence is already encoded in
the per-shift bounds); assigning positions from both ends beats
sequential order by 4–5x in nodes; proof difficulty jumps irregularly
with N; heuristics rarely hit the optimum. Inspired by
arXiv:2612.40087 (abstract only; the author's dual-certificate bounds
and length 67–71 optima are not reproduced).
