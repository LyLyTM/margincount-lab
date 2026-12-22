# margincount-lab

Đếm **chính xác** số ma trận có tổng hàng/cột cho trước (margin), với trọng
số cục bộ từ hàm sinh `F(z) = sum_t w_t z^t`: mỗi ma trận `A` đóng góp
`prod_ij w_{A_ij}`. Các trường hợp đặc biệt: `F = 1` (chỉ ma trận 0),
`F = 1 + z` (ma trận nhị phân), `F = 1/(1-z)` (bảng contingency nguyên
không âm), `F = 1/(1-z)^2` (`w_t = t+1`), phần tử bị chặn, trọng số có dấu,
và đồ thị đơn có nhãn theo dãy bậc.

Lấy cảm hứng từ abstract arXiv:2612.34544, *A Complexity Dichotomy for
Counting Matrices with Prescribed Margins* (Liu, Meng; nộp 21/12/2026):
với margin unary, đếm có trọng số là đa thức khi `F = 1` và #P-đầy đủ mọi
trường hợp còn lại, kể cả khi mọi tổng cột bằng nhau. Chỉ đọc abstract nên
đây là **tái dựng tường minh** ở quy mô nhỏ: DP chính xác trên tuple tổng
cột còn lại (giữ đã sắp xếp, vì số đếm bất biến dưới hoán vị cột), đối chiếu
vét cạn, Gale–Ryser và Erdős–Gallai. Thư viện chuẩn thuần, số học
`Fraction` chính xác.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 22 test
python3 benchmarks/benchmark.py            # 8 bảng số liệu
```

## Phát hiện chính (số liệu từ benchmark)

1. **Lưỡng phân sắc như dao cạo.** `F = 1` cho đúng 1 ma trận (ma trận 0) ở
   margin 0 và 0 ở mọi margin dương; bất kỳ trọng số nào khác cũng bùng nổ:
   margin `(3,3,3)/(3,3,3)` cho 1 (nhị phân), 55 (contingency), 11.264
   (`w_t = t+1`), 28.160 (`w_t = 2^t`). Trọng số có dấu `w_t = (-1)^t` cho
   đúng `(-1)^{tổng}` lần số contingency (ở đây −55) vì
   `prod (-1)^{a_ij} = (-1)^{sum a_ij}` không đổi trên mọi ma trận — triệt
   tiêu không xảy ra.
2. **Ma trận nhị phân đều và phần contingency của chúng.** Số ma trận nhị
   phân `n×n` margin đều `d`: n=6 cho 720, 67.950, 297.200 (d=1,2,3); n=7
   d=3 cho 68.938.800. So với contingency cùng margin, tỉ lệ nhị phân ở d=2
   bám ~34% (31,91% n=4 → 34,41% n=8) nhưng sụp xuống ~1,5% ở d=3 và
   ~0,01% ở d=4 — phần tử ≥2 gần như chắc chắn xuất hiện khi margin dày.
3. **Tăng trưởng Ehrhart của đa diện Birkhoff.** Số bảng contingency margin
   `(s,…,s)` là đa thức theo `s` bậc `(k−1)²`; hệ số dẫn (thể tích Birkhoff
   `B_k`) là 1/8 (k=3), 11/11340 ≈ 0,000970 (k=4),
   188723/836911595520 ≈ 2,25×10⁻⁷ (k=5), kiểm bằng sai phân hữu hạn chính
   xác (sai phân bậc `(k−1)²+1` triệt tiêu). Tỉ lệ `count/s^{(k−1)²}` hội tụ
   rất chậm từ trên: k=4 còn 0,003907 ở s=12, gấp 4 lần giới hạn.
4. **Đồ thị theo dãy bậc nhỏ hơn ma trận nhị phân rất nhiều.** Đồ thị đơn có
   nhãn đều bậc d: n=8 cho 105, 3.507, 19.355 (d=1,2,3); n=10 d=4 cho
   66.462.606. Cùng margin (2,…,2) n=6: ma trận nhị phân 67.950 so đồ thị
   đơn chỉ 70 — đối xứng + cấm khuyên cắt gần 1000 lần. Census: Erdős–Gallai
   khớp `count > 0` trên toàn bộ 46.656 dãy bậc n=6, Gale–Ryser khớp trên
   38.165 cặp margin 4×4 (kiểm ngoài benchmark).
5. **Margin đều là trường hợp đếm lớn nhất.** Tổng cố định 12 trên 4×4
   contingency: margin đều (3,3,3,3) cho 2.008, lệch (6,3,2,1) còn 271
   (cột đều) / 604, dồn (6,6,0,0) còn 7/44, cực đoan (12,0,0,0) đúng 1.
   Tính #P-khó ngay cả khi mọi tổng cột bằng nhau của abstract không đến từ
   số lượng nghiệm ít.
6. **Phân phối phần tử hẹp hơn hình học.** Bảng contingency đều 5×5 s=10
   (trung bình phần tử 2): P(0)=0,2490, P(1)=0,2236, P(2)=0,1853,
   P(≥6)=0,0479 — hẹp rõ so hình học cùng trung bình (P(0)=1/3). Chặn phần
   tử: 4×4 s=4 chỉ 23,37% bảng có mọi phần tử ≤2, 83,92% có ≤3, và đúng
   1/10.147 bảng là nhị phân (ma trận toàn 1).
7. **Nhân bản margin.** Margin `s·(2,1,1)` (3×3) cho 1, 7, 26, 70, 155, 301,
   532, 876, 1.365 với sai phân bậc 4 hằng = 4 (đa thức Ehrhart bậc 4).
   Lặp lại margin (2,2) thành 8×8: contingency 545.007.960, nhị phân
   187.530.840 — tỉ lệ nhị phân 34,41% như mục 2.
8. **Sắp xếp trạng thái DP cắt 10–100 lần.** Trạng thái tổng cột còn lại giữ
   đã sắp xếp: nhị phân 6×6 d=3 chỉ 25 trạng thái so 1.135 không sắp xếp;
   contingency 5×5 s=6: 80 so 2.802; 4×4 s=12: 156 so 2.381. Nhưng số chuyển
   trạng thái vẫn phình theo margin (21.907 ở s=12) — đúng tinh thần
   #P-khó với margin unary: DP đa thức theo giá trị margin, không theo
   log của nó.

## Giới hạn

Chỉ đọc abstract; chứng minh lưỡng phân, đồng nhất thức nhân bản margin và
tiêu chuẩn không triệt tiêu của bài báo chưa tái dựng — ở đây chỉ đếm chính
xác quy mô nhỏ và kiểm các hệ quả đếm được. Kostka/Littlewood–Richardson và
mảng nhiều chiều chưa xét.

## English summary

Exact counting of matrices with prescribed margins under local weights
`F(z) = sum w_t z^t`, inspired by arXiv:2612.34544 (polynomial only for
`F = 1`, #P-complete otherwise, even with all column sums equal). A sorted
remaining-column DP with exact `Fraction` arithmetic, checked against brute
force, Gale–Ryser (38,165 margin pairs) and Erdős–Gallai (46,656 degree
sequences). Findings: binary regular counts (297,200 for 6×6 d=3;
68,938,800 for 7×7 d=3) are ~34% of contingency counts at d=2 but ~1.5% at
d=3; contingency counts are Ehrhart polynomials of degree `(k−1)²` with
Birkhoff volumes 1/8, 11/11340, 188723/836911595520; labelled regular graphs
are far fewer than binary matrices (70 vs 67,950 at n=6, d=2); equal margins
maximise the count; entry distributions are narrower than geometric; sorting
DP states cuts the state space 10–100× while transitions still grow with the
margin values. Standard library only; 22 tests, 8 benchmark tables.
