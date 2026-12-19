# xysum-lab

Mô phỏng đồ chơi của **sắp xếp X+Y nhạy theo độ lớn support**, từ bài báo
*Support-sensitive X+Y sorting using only comparisons of pair sums*
(Wang, Ren & Li, arXiv:2612.28799, nộp 17/12/2026).

> **English summary.** A pure-Python toy simulation of support-sensitive
> X+Y sorting (arXiv:2612.28799): two nondecreasing arrays of length n,
> list all n² index pairs in order of their sums using only comparisons
> of pair sums, where S is the number of distinct sums. The paper gives
> a deterministic balanced row-merge in O(N[1+log₂(1+S/n)]) — Θ(N) when
> S=O(n), robust to O(n/log n) unknown outliers — and a Las Vegas
> forest + finite-field kernel fingerprint algorithm in O(N+S log n)
> expected time whose final sort has S+O(n^{7/4}) representatives.
> Both are re-implemented faithfully here with exact
> comparison/record/representative counting against heap merge and
> full sort. Main findings: balanced merging is already near-linear
> whenever S is small (AP support S=255 at n=128: 16,577 merge steps
> vs 130,063 heap comparisons; even 64 unknown outliers per array keep
> it at 238k steps vs 703k heap), and orientation matters exactly as
> Example 1 says (original construction reads 385,568 records
> X-rows-first vs 155,168 transposed at n=256, first levels all N;
> the symmetric construction is identical in both orientations). The
> forest and the draw batch are individually weak but synergistic:
> on scales128 (S=4,552) draws alone leave 15,871 representatives and
> the forest alone 12,153, together 4,870; on scales256 draws alone
> leave 64,960 of 65,536 (mirroring the paper's 65,101) and the forest
> cuts it to 12,256 near S=11,776. Direct merging of the same observed
> equalities removes only 30–43% of the redundancy where the kernel
> partition removes 97–100% (paper: 14.2% vs 98.4% on blocks).
> Marking denser than the paper's rate *destroys* the forest in the
> toy regime: at mark probability 1/2 most listed cells have both
> endpoints marked, collapse onto the star vertex, and edges fall
> 199→130→0 at probability 1, while 1/16–1/8 already reach R=S with a
> quarter of the partial-sort comparisons. Draws-only compression has
> a sharp phase transition between d and 2d draws (15,871→4,552=S).
> Excess R−S is far below the n^{7/4} allowance (≤0.065·n^{7/4},
> exactly 0 on AP/original), interleaving copies cuts expected excess
> 205→19 at 8 copies, and forcing small fingerprint primes (≤101)
> makes every verification fail and falls back to all cells, as in
> the paper's modulus-2 control. In raw comparison count the forest
> pipeline still loses to balanced merging at toy scale (partial sort
> is 41–79% of its comparisons) and to heap merge when S=N
> (300k vs 131k), matching the paper's timing tables where heap
> remains faster in practice.

## Bài báo nói gì

Cho hai mảng không giảm `X, Y` độ dài `n`, liệt kê mọi cặp `(i, j)` theo
thứ tự `X[i] + Y[j]` tăng dần (hoà phá theo từ điển), chỉ được truy cập
số thực qua truy vấn `Less(i,j,k,ℓ)`: `X[i]+Y[j] < X[k]+Y[ℓ]`. Đặt
`N = n²`, `S` = số tổng phân biệt. Gộp heap `n` hàng đã sắp tốn
`O(N log n)`. Nếu biết trước các đẳng thức, chỉ cần sắp một đại diện cho
mỗi tổng phân biệt rồi mở rộng lớp hoà — thách thức là tìm đủ đẳng thức
trước khi sắp. Hai đẳng thức có thể suy ra đẳng thức thứ ba ngoài vùng
đã nhìn: `X=(0,1,3)`, `X0+Y1=X1+Y0` và `X1+Y2=X2+Y1` cộng lại cho
`X0+Y2=X2+Y0`.

Kết quả chính (số tác giả công bố, chưa tự tái lập ở quy mô thật):

- **Gộp hàng cân bằng xác định**: gộp các khối hàng kề nhau theo cây cân
  bằng, nối danh sách chỉ số khi hoà. Thời gian
  `O(N[1+log₂(1+S/n)])` và `O(N + Σ_v r_v log(n/r_v))` (`r_v` = số hàng
  chứa tổng `v`), nên `Θ(N)` khi `S=O(n)`, và vẫn `Θ(N)` với
  `O(n/log n)` outlier chưa biết mỗi mảng nếu phần còn lại có `O(n)`
  tổng phân biệt (Theorem 1, Corollary 1).
- **Forest + fingerprint Las Vegas**: đánh dấu mỗi nhãn hàng/cột với xác
  suất `1/T`, `T=2^{⌈log₂n/4⌉}`; sắp các ô có ít nhất một đầu được đánh
  dấu; giữ một forest tối đa `2n` đẳng thức từ các run hoà; rút thêm một
  batch `d=a+b` cặp tổng bằng nhau (ô đều, bạn đều trong lớp hoà, tìm
  lớp bằng staircase scan); nhóm mọi ô theo fingerprint hạt nhân
  trường hữu hạn của ma trận đẳng thức, kiểm chứng từng nhóm, sắp chỉ
  các đại diện. Kỳ vọng `O(N + S log n)`, số đại diện
  `S + O(n^{7/4})`; đan xen hằng số bản sao cho xác suất `1−n^{−c}`.
- Ví dụ 1: họ đối xứng `S=Θ(n^{3/2})` làm gộp cân bằng tốn `Ω(N log n)`
  ở cả hai hướng, trong khi thuật toán forest đạt `Θ(N)` kỳ vọng.
- Thực nghiệm của bài báo: trên instance hai thang 65.536 cặp, thêm
  forest vào cùng mẫu rút giảm trung vị số đại diện 65.101 → 11.918
  (S=11.674); trên blocks, gộp trực tiếp các đẳng thức quan sát được chỉ
  loại 14,2% độ dư thừa so với 98,4% của fingerprint hạt nhân; nhưng
  heap tối ưu vẫn nhanh hơn cả hai thuật toán mới trong thời gian thực
  (bảng 5: heap 0,80s so với một-batch 3,54s ở n=4096).

## Mô phỏng này làm gì

Cài đặt trung thành cả hai thuật toán ở quy mô đồ chơi, đếm chính xác
so sánh/record/đại diện, đối chiếu oracle liệt kê mọi tổng:

- `oracle`: S, bội số, `r_v`, độ dư thừa `N−S`, số đẳng thức `Σ C(m,2)`.
- `balanced_merge` (Algorithm 1) + `theorem1_bounds`, cả hai hướng trục.
- `heap_merge`, mergesort đầy đủ làm baseline đếm so sánh.
- `forest_kernel` (Algorithm 2): khử trùng trục, đánh dấu, sắp một
  phần, forest qua đỉnh star, batch rút + staircase scan, fingerprint
  hạt nhân `F_p` (khử Gauss thưa Markowitz tự cài), kiểm chứng nhóm,
  tối đa 8 chiều, fallback khi mọi kiểm chứng hỏng. Cùng một mẫu tính
  luôn các ablation: chỉ rút, chỉ forest, gộp trực tiếp (union-find).
- Các họ instance: AP (S=2n−1), distinct (S=N), original/symmetric của
  Ví dụ 1 (S khớp đúng bảng 4 của bài báo: 568/4.336 và 138/822/5.358),
  two-scale tự dựng (S=Θ(n^{3/2})), blocks, ngẫu nhiên theo span,
  outlier, trùng lặp giá trị.

Chạy: `python3 -m unittest discover -s tests` (23 test),
`python3 benchmarks/bench_xysum.py` (17 bảng, ~5 phút).

## Phát hiện chính (đồ chơi, n ≤ 256)

1. **Gộp cân bằng đã gần tuyến tính khi S nhỏ; heap thua xa.** AP n=128
   (S=255): 16.577 bước gộp ≈ N, heap 130.063 so sánh, full sort
   114.688. Symmetric n=256 (S=2.035): 130.268 bước ≈ 2N so với heap
   646.257. Chỉ khi S=N gộp cân bằng mới về ngang full sort
   (523.264 so với 524.288 ở n=256). Records đọc nằm trong 0,54–1,11×
   cận `N[1+log₂(1+S/n)]` của Theorem 1.
2. **Hướng trục đúng như Ví dụ 1.** Original n=256: đọc 385.568 records
   theo hàng X (các level đầu đều đủ N=65.536 vì dư modulo g phân biệt)
   so với 155.168 khi chuyển vị. Symmetric: hai hướng giống hệt từng
   level (194.920) — không hướng nào cứu được, đúng lý do cần forest.
3. **Outlier chưa biết gần như miễn phí.** Nền AP n=256 thêm k outlier
   mỗi mảng: k=8 → S=4.343, bước gộp 94.414 (1,44N); k=64=n/4 →
   S=21.806, 238.082 bước, vẫn dưới heap 703.150. Cận Corollary 1
   không hề chặt ở quy mô này.
4. **Forest và batch rút riêng lẻ yếu, hợp lại mạnh.** scales128
   (S=4.552): chỉ rút còn 15.871 đại diện, chỉ forest còn 12.153, cả
   hai còn 4.870. scales256: chỉ rút 64.960/65.536 (gần như không nén,
   khớp 65.101 của bài báo), thêm forest còn 12.256 so với S=11.776.
   AP/original đạt đúng R=S ở trung vị; symmetric128 còn 950 so với
   S=822.
5. **Hạt nhân thắng gộp trực tiếp áp đảo trên cùng mẫu.** Độ dư thừa bị
   loại: scales 29,5% (trực tiếp) so với 97,3% (hạt nhân); AP 43,0% so
   với 100%; symmetric 40,9% so với 99,2%. Một phương trình hạt nhân
   dùng mọi tổ hợp tuyến tính của các đẳng thức đã mẫu — đây là toàn bộ
   cơ chế, không phải số đẳng thức quan sát được.
6. **Đánh dấu dày hơn phá forest.** scales128: xác suất đánh dấu
   1/16 và 1/8 đã đạt R=S=4.552 với listed 2.342/3.952 ô; tỉ lệ bài
   báo 1/4 (T=4 ở n=128) cho R=4.870 và listed 6.984; 1/2 thì cạnh
   forest tụt 199→130 và R=5.439; đánh dấu tất cả thì mọi ô gán vào
   đỉnh star, forest 0 cạnh, R quay về mức chỉ-rút 15.871. Cơ chế:
   ô hai đầu cùng đánh dấu không đóng góp thông tin thành phần.
7. **Ngưỡng pha của batch rút.** Chỉ-rút trên scales128: d lần rút còn
   15.871 đại diện, 2d lần rút sụp thẳng xuống 4.552=S và đứng yên tới
   16d. Forest+1d (4.870) nằm ngay trước vách — forest thay thế gần
   đúng một batch rút thứ hai. Lãng phí rút: 73/256 lần rút tự ghép
   chính mình trên scales (lớp hoà nhỏ), chỉ 2/256 trên AP.
8. **Excess nhỏ hơn nhiều so với n^{7/4}.** Trung vị R−S: scales
   n=128 là 318 (0,065·n^{7/4}), n=256 là 480 (0,029·n^{7/4});
   symmetric 128/256; AP và original bằng 0. Phân phối excess
   scales128 trên 30 seed: min 0, trung vị 243, max 460; đan xen bản
   sao lấy min: kỳ vọng excess 205 → 129 (2 bản) → 64 (4) → 19 (8),
   xác suất chạm đúng S tăng 0,21 → 0,84.
9. **Prime fingerprint nhỏ = fallback toàn bộ.** Ép prime
   2/3/5/101 trên AP64: cả 8 chiều kiểm chứng đều hỏng, R=N=4.096,
   khớp kiểm soát modulus-2 của bài báo. Prime đúng thang
   `[H,2H)`: AP xong trong 1 chiều, scales luôn cần đúng 2 chiều
   (20/20 seed) — kiểm chứng chiều đầu gần như luôn có nhóm lẫn.
10. **Đếm so sánh thuần, forest chưa thắng ở quy mô đồ chơi.** Tổng so
    sánh pipeline forest n=128: AP 86.076 (sắp một phần chiếm 79%),
    symmetric 91.127, scales 143.701 — đều dưới heap nhưng trên xa
    bước gộp cân bằng (16.577/31.625/33.562). Khi S=N: forest 300.361
    so với heap 130.915 — trả giá sắp một phần + kiểm chứng mà không
    nén được gì, đúng bảng thời gian của bài báo. Lợi thế tiệm cận
    `Θ(N)` so với `Ω(N log n)` trên họ đối xứng cần n lớn hơn nhiều
    mới lộ qua hằng số.
11. **Đếm đẳng thức ≠ đếm dư thừa.** AP n=128: ΣC(m,2)=690.880 đẳng
    thức nhưng chỉ 16.129 ô dư thừa (tỉ lệ 42,8×); scales tỉ lệ 2,2×.
    Xác suất hai ô ngẫu nhiên cùng lớp chỉ 0,0052 (AP) và 0,0003
    (scales) — lý do bài báo phải trọng số hoá đẳng thức ngoại lệ thay
    vì đếm phương trình.
12. **Trùng lặp trục và span ngẫu nhiên.** Khử trùng trục thu lưới
    128²=16.384 xuống P=16 khi chỉ ~4 giá trị phân biệt mỗi trục, nhưng
    R vẫn vượt S (224 so với 159 ở ~16 giá trị) vì d nhỏ nên batch rút
    cũng nhỏ. Quét span ngẫu nhiên n=128: R=S tới span 4.096
    (S=6.254), excess xuất hiện khi S tiến gần N (span 65.536:
    S=15.161, R=16.201); bước gộp cân bằng tăng đơn điệu theo S trong
    khi so sánh heap gần như phẳng (thậm chí giảm nhẹ khi ít hoà).

## Giới hạn

Đồ chơi Python thuần, n ≤ 256; khử Gauss thưa trên `F_p` thay cho
Krylov của bài báo; fingerprint chính xác dùng toàn bộ cơ sở hạt nhân
(bài báo rút vector hạt nhân ngẫu nhiên — bản ngẫu nhiên cũng cài và
đối chiếu, cho cùng R khi kiểm chứng qua). Họ two-scale là biến thể tự
dựng cùng thang S=Θ(n^{3/2}), không phải instance gốc của tác giả.
Số liệu bài báo là số tác giả công bố, chưa tái lập ở quy mô thật.

## Cấu trúc

- `xysum_lab/core.py` — oracle, hai thuật toán, baseline, họ instance.
- `tests/test_core.py` — 23 test (khớp oracle, S của Ví dụ 1, hạt nhân,
  fallback prime nhỏ, forest thắng rút-trực tiếp...).
- `benchmarks/bench_xysum.py` — 17 bảng số liệu ở trên.
