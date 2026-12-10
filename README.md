# BinaryStar-Toolkit

![Status](https://img.shields.io/badge/Status-Prototype%20%2F%20Utility%20Suite-blue)
![Python](https://img.shields.io/badge/Python-3.9%2B-2c6e49)
![Domain](https://img.shields.io/badge/Astrophysics-Eclipsing%20%26%20SB2%20Binaries-1d6f72)

**BinaryStar-Toolkit**, örten ve çift çizgili tayfsal çift yıldız (**SB2**) araştırmaları için geliştirilmiş, grafik kullanıcı arayüzüne (GUI) sahip yardımcı Python araçlarından oluşan bir yazılım paketidir. Bu araç seti; ayrıntılı modelleme öncesinde gözlemsel verilerden **başlangıç parametrelerinin** ($T_0$, $P$, ön Kepler yörünge öğeleri) kolayca belirlenmesini ve ışık eğrisi ile dikine hız çözümlerinden elde edilen fiziksel parametrelerin **evrim yolları yardımıyla model–gözlem uyumunun** hızlıca görselleştirilip test edilmesini amaçlar.

## Dahil Edilen Araçlar

### 1. `ETV.py` — Tutulma Zamanlaması Değişimleri ($O-C$) Aracı
* Örten çift yıldızların ışık eğrilerinden başlangıç referans minimum zamanını ($T_0$) ve yörünge dönemini ($P$) belirlemek için kullanılır.
* Mevcut sürümde minimum zamanlarını ölçmek ve $O-C$ diyagramları üzerinden ön efemeris hesabı yapmak amacıyla yalnızca **Gauss profili fiti (Gaussian fitting)** yöntemi yer almaktadır.

### 2. `rv_difcor.py` — Ön Dikine Hız (RV) Yörünge Modelleme Aracı
* Daha kapsamlı **KeplerMC** yazılımının ilk test aşamaları için hazırlanmış, daha sade ve prototip düzeyinde bir ön yörünge analiz arayüzüdür.
* Arayüz tasarımı başlangıç düzeyinde olmasına karşın, arka planda çalışan tüm temel astronomi ve astrofizik yörünge hesaplama formülleri bilimsel açıdan eksiksiz ve doğrudur. *(Gelişmiş Bayesci MCMC örneklemesi ve çok parametreli yörünge çözümleri için **KeplerMC** deposunu inceleyebilirsiniz.)*

### 3. `mist_gui.py` — MIST Evrim Yolları ve Eşyaş Eğrileri Çizim Arayüzü
* Işık eğrisi ve dikine hız analizlerinden elde edilen mutlak yıldız parametrelerini **MIST** (*MESA Isochrones and Stellar Tracks*) evrim yolları ve eşyaş eğrileriyle (H–R, Kiel $\log g - T_{\text{eff}}$ ve Kütle–Yarıçap diyagramları) karşılaştırmak için pratik bir grafik çizim kolaylığı sunar.

## Kurulum

1. Betik dosyalarını (`ETV.py`, `rv_difcor.py`, `mist_gui.py`) yerel bir klasöre indirin.
2. İlgili dizinde bir terminal açarak Python sanal ortamı oluşturun ve gerekli kütüphaneleri yükleyin:

```bash
python3 -m venv venv
source venv/bin/activate
pip install numpy scipy matplotlib PyQt5
```

## Kullanım

Analiz aşamanıza göre ilgili grafik arayüzünü doğrudan terminal üzerinden başlatabilirsiniz:

```bash
# 1. Gauss yöntemiyle ışık eğrisinden başlangıç T0 ve P değerlerini belirlemek için:
python3 ETV.py

# 2. Dikine hız (RV) yörünge çözümlerini MCMC ile incelemek için:
python3 rv_difcor.py

# 3. Elde edilen çift yıldız parametrelerini MIST evrim yollarıyla kıyaslamak için:
python3 mist_gui.py
```

## Bilimsel Atıf (MIST)

Akademik çalışmalarınızda `mist_gui.py` aracını **MIST** evrim yolları ve eşyaş eğrileriyle birlikte kullanırken lütfen ilgili MIST makalelerine atıfta bulunun:
* **Dotter, A. (2016).** *MESA Isochrones and Stellar Tracks (MIST) 0: Methods for the Construction of Stellar Isochrones.* ApJS, 222, 8.
* **Choi, J., Dotter, A., Conroy, C., et al. (2016).** *Mesa Isochrones and Stellar Tracks (MIST). I. Solar-scaled Models.* ApJ, 823, 102.

## Geliştirme Notu

> [!NOTE]
> Bu kodların geliştirilmesi sürecinde **hata ayıklama (bug fixing)**, **kod optimizasyonu** ve **arayüz görsel düzenlemeleri** (renk paleti, yazı fontu vb.) aşamalarında yapay zekadan destek alınmıştır. Temel astronomi ve astrofizik formülasyonları, başlangıç parametre hesaplamaları ve bilimsel doğrulamalar yazar tarafından gerçekleştirilmiştir.
