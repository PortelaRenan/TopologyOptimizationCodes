<div align="center">

# 🧱 ESO and BESO Topology Optimization in MATLAB

**Evolutionary structural optimization codes for compliance, natural frequency and stress criteria**

![MATLAB](https://img.shields.io/badge/MATLAB-0076A8?logo=mathworks&logoColor=white)
![Topic](https://img.shields.io/badge/topic-topology%20optimization-blueviolet)
![License](https://img.shields.io/badge/license-MIT-green)
![Status](https://img.shields.io/badge/status-archive-lightgrey)

[About](#-about) · [Contents](#-contents) · [Methods](#-methods) · [How to run](#-how-to-run) · [References](#-references) · [Contact](#-contact)

</div>

---

## 📌 About

This repository gathers MATLAB codes for **topology optimization** of continuum structures using the **ESO** (Evolutionary Structural Optimization) and **BESO** (Bi-directional Evolutionary Structural Optimization) methods.

The codes were developed as part of my graduate coursework at **UNICAMP** (University of Campinas, Brazil), in course **IM437J**, during my Master's in Mechanical Engineering. Each script solves one assignment of the course, using different optimization criteria (compliance, natural frequency and stress) and different geometries.

They are meant as **study material**: short, self-contained scripts that show how evolutionary topology optimization works from the finite element model to the final layout.

## 📂 Contents

| File | Method | Criterion | Problem |
|---|---|---|---|
| [`eso_stress.m`](eso_stress.m) | ESO | Stress | Assignment 2 |
| [`eso_compliance.m`](eso_compliance.m) | ESO | Compliance | Assignment 3 |
| [`eso_frequency.m`](eso_frequency.m) | ESO | Natural frequency | Assignment 4 |
| [`beso_compliance_geometry01.m`](beso_compliance_geometry01.m) | BESO | Compliance | Assignment 5, geometry 01 |
| [`beso_compliance_geometry02.m`](beso_compliance_geometry02.m) | BESO | Compliance | Assignment 5, geometry 02 |
| [`beso_frequency_geometry01.m`](beso_frequency_geometry01.m) | BESO | Natural frequency | Assignment 6, geometry 01 |
| [`beso_frequency_geometry02.m`](beso_frequency_geometry02.m) | BESO | Natural frequency | Assignment 6, geometry 02 |
| [`beso_beam_frequency_geometry01.m`](beso_beam_frequency_geometry01.m) | BESO | Natural frequency | Assignment 7, beam, geometry 01 |
| [`beso_beam_frequency_geometry02.m`](beso_beam_frequency_geometry02.m) | BESO | Natural frequency | Assignment 7, beam, geometry 02 |

The file names follow the pattern `method_criterion_geometry`, so `beso_frequency_geometry02.m` is the BESO code with a natural frequency criterion for the second geometry.

## 🖼️ Results

Final layouts of three of the cases (dark = material kept):

| ESO, stress (`eso_stress.m`) | ESO, compliance (`eso_compliance.m`) | BESO, compliance (`beso_compliance_geometry01.m`) |
|:---:|:---:|:---:|
| ![ESO stress](images/eso_stress.png) | ![ESO compliance](images/eso_compliance.png) | ![BESO compliance](images/beso_compliance_geometry01.png) |

The ESO compliance layout has thin, one-element-wide members, as is typical when no sensitivity filter is used; BESO, which can also add material back, gives a cleaner truss-like layout here. Images were produced by running the scripts in GNU Octave 8.4 and redrawing the final element set.

## 🧠 Methods

- **ESO**: starts from the full design domain and gradually **removes** the elements that contribute least to the chosen criterion (for example, the lowest stress), until the structure converges to an efficient layout.
- **BESO**: an extension of ESO that is **bi-directional**: besides removing inefficient elements, it can also **add** material back where it is needed, which usually gives better and more stable results.

Three criteria are explored:

| Criterion | Idea |
|---|---|
| **Compliance** | Make the structure as stiff as possible for a given amount of material |
| **Natural frequency** | Shape the structure to change its vibration frequencies |
| **Stress** | Remove material from low-stress regions |

## 🚀 How to run

**Requirements:** MATLAB.

```matlab
% 1. Clone or download this repository and open the folder in MATLAB
% 2. Run any script by typing its name in the Command Window:
beso_compliance_geometry01
```

You can also open a script in the MATLAB editor and click **Run**. The scripts are standalone, so no extra files are needed. Plots of the topology evolve during the iterations.

## 📚 References

- Xie, Y. M. and Steven, G. P. (1993). *A simple evolutionary procedure for structural optimization*. Computers & Structures, 49(5), 885-896.
- Huang, X. and Xie, Y. M. (2010). *Evolutionary Topology Optimization of Continuum Structures: Methods and Applications*. Wiley.

## 🤝 How to contribute

Suggestions and fixes are welcome. Open an [issue](../../issues) or send a **Pull Request**.

## 🔗 Related projects

- [fem-python-lab](https://github.com/RenanMP12/fem-python-lab): FEM and numerical methods scripts in Python
- [AE-245](https://github.com/RenanMP12/AE-245): Finite Element Method coursework at ITA
- [Finite-Element-Codes](https://github.com/RenanMP12/Finite-Element-Codes): finite element codes in Matlab

## 📜 License

Distributed under the **MIT** license. See the [`LICENSE`](LICENSE) file for details.

## 📬 Contact

**Renan Portela**, PhD in Mechanical Engineering (University of Waterloo, Canada) · Master's in Mechanical Engineering (UNICAMP)

[![LinkedIn](https://img.shields.io/badge/LinkedIn-0A66C2?logo=linkedin&logoColor=white)](https://www.linkedin.com/in/renan-miranda-portela/)


---

<div align="center">

⭐ If this repository helped you, leave a star!

</div>
