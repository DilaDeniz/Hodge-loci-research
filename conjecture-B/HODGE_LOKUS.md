# HODGE_LOKUS — çalışma kaydı (devam)

## 2026-11-16 — Conjecture B, ilk basamaklar (madde 7)

Bölge R: d=3, m≥3; d=4,5, m≥2; d≥6, m≥1 (seviye ≥4'ün tamamı; d ≥ 2+3/m, kuintik yüzeyler hariç).

- Lineer normal form (her f): h_τ(1) ≥ m+1; eşitlik ⇔ I_τ = (ℓ)+J_f. Değişmez k0 = dim(K∩W);
  f = f0(x') + Σ y''_j h_j + O(y²); X∩P koni, tepe Λ = P^{k0−1} ⊂ X; gerçek döngü ⇔ k0 = m+1.
- Sahte katmanlar: codim F_{k0} ≥ φ(k0) > c_lin (R'de, k0 ≤ m); φ kesin (log 02).
- Sıra ideali modeli (EGH noktaları; Clements–Lindström, Abedelfatah): h(d) ≥ Λ(h(1)); h(d) ≤ c_lin ⇒ h(1) = m+1.
- Açıklık + düz limit: U★ yoğun Zariski açık, bölünen-Jacobian lokusunu (Fermat, köşegen, ikili formlar toplamı) içerir.
- Taban basamağı (teorem): U★ ile kesişen her bileşen için codim ≥ c_lin, eşitlik ⇔ P^m içeren hiperyüzeyler.
  Sahte lineer döngüler (Duque–Villaflor): NL(δ) tekil, c_lin eşboyutlu bileşen yok. EGH(Jacobian) ⇒ lineer döngü sanısı.
- Merdiven Λ(k): bilinen bütün aileler uyuyor, eşitlik yalnız lineer ve kuadrik basamakta (log 03–05).
- Kuadrik basamağı (d ≥ 4, seviye ≥ 4): h(1) ≥ m+2 ⇒ h(d) ≥ c_quad; eşitlik ⇔ CI (ℓ^m, q, a, G^m) (linkage).
  Sahte kuadrik katmanları: Conjecture B₁ (jenerik konumda ayrık, log 06).
- Kübikler: ikinci basamak determinantal (D bloğu h(1)'i 2 artırır).

Sıradaki adım: Conjecture B₁'in özel konfigürasyonları; kübiklerde D-basamağı; EGH'yi Jacobian idealleri için genişletmek.
Dosyalar: tex/conjB_section.tex (NOTE v3.7'ye \input), NOTE_conjB_rungs.pdf, code/*.py (run_all.sh), logs/01–07.

## 2026-11-16 (öğleden sonra) — madde 7: düzeltme, yeni sonuçlar, kalanlar

- DÜZELTME: "kübiklerde ikinci basamak determinantal" yanlıştı. Kübik ikinci basamak T_m ailesi:
  bir P^{m+1} içinde üç m-düzlem (P^{m−1}'de kesişen iki m-düzlem), sınıf a[P1]+b[P2].
  Fermat'ta (1,3,1)⊗(1,1)^{m−1} sınıfı: h(1)=m+2, h(3)=Λ(m+2) (onkatlıda 26). codim T_m = C(m+4,3)−(m+1)(m+4)
  (2,7,16,30), fazlalık = m−1. m=3, T_3'ün genel noktası: h=(1,5,9,5,1), teğet 5, aile 7. ω1+ω2+ω3=0.
- Sahte kuadrik katmanları (Önerme, kanıtlı sınır β(k)): k ≤ m katmanları c_quad'ın üstünde (seviye ≥4, d ≤ 40, m ≤ 60).
  k = m+1 yalnız (4,3),(4,4),(5,3),(6,2),(7,2),(8,2),(9,2)'de açık; genel konumda onlar da ayrık (log 06, 12).
  dim K' = m+2 her zaman.

Madde 7'de kalanlar (sırayla):
 7a. Kübik ikinci basamak: T_m üzerinde ikinci mertebe formu II(λ), λ=b/a, λ_c=1 (üçüncü düzlem); m ≥ 5.
     Önce T_5'in genel noktasında h(3) (26 ile 30 arası) — 12 değişken, Singular ya da seyrek lineer cebir gerek.
 7b. Conjecture B₁: k=m+1 katmanı (7 durum, özel konum); k=m+2'de özel (q,a) için K'=W ⇒ q | f|_Π; β(k)>c_quad her (d,m) için kapalı form.
 7c. Tekil kuadrikler: rank q < m+2. Rank 2 = derece d'de iki m-düzlem (P^{m−1}'de kesişen), Theorem E ile bağla.
 7d. Üst basamaklar: h(1) ≥ m+3'te Λ(k)'yı tutturan sınıfların sınıflandırması (Λ(m+3): 31, 68, 35, 50).
 7e. Bütün bileşenler: her düzgün formun Jacobian ideali için EGH (U★ varsayımını kaldırır).
 7f. NOTE.tex v3.7'ye yerleştirme (v3.6 paketi gerekli).
Sonra: madde 1–6 ve 8.
