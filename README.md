# cpu-contact-solver

OpenMP の接触ソルバ。**PPF（ppf-contact-solver）の代替**で、仕様を SHELL + STATIC に減らしたもの。

ピンは無い。描画も無い。Housei とは無関係。ホストは後から別エクステンションで足す。

## 持つもの

- SHELL / STATIC
- 1:1 ステッチ
- Young / bend / 重力 / 空気抵抗
- **strain-limit**（面の最大伸び）
- 自己接触と SHELL–STATIC。ギャップ + CCD。交差が増えたフレームは破棄

## 持たないもの

ピン、SOLID / ROD / RIGID / SAND、塑性、レンダラ、PPF フロントエンド。

## ビルド

```bat
tools\build-msvc.bat
```

成果物は `build/cpu_contact.dll`（`VCOMP140.DLL` が必要）。

```
create → add_shell → add_static? → set_stitches? → set_param → step → fetch
```

単位はメートル。デフォルト重力は `(0, -9.8, 0)`（PPF 例と同じ Y-up）。
