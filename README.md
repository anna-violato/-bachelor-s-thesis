# 📚 Thesis Title: Pharmacokinetic Modeling of Doxorubicin in Multiple Myeloma Cells Using a Population Approach

This repository contains my Bachelor's thesis and the related MATLAB scripts used for simulations and pharmacokinetic analysis.  

---

## 📄 Contents

- `Violato_Anna_THESIS.pdf` → complete thesis document  
- `MATLAB_material/` → folder with MATLAB scripts and functions  
- other supporting files (figures, data, etc.)

---

## 📝 Abstract

Multiple Myeloma (MM) is a hematological malignancy characterized by the proliferation of malignant plasma cells within the bone marrow. Among the drugs used in the chemotherapy treatment of MM is Doxorubicin (DOXO).  

In order to optimize DOXO treatment, a compartmental model has recently been developed to study the pharmacokinetics (PK) of DOXO in MM cells. Previous work assumed that DOXO distributes homogeneously among treated cells and that measurements are error-free.  

The aim of this thesis is to compare the predictions of the developed model using different population approaches to validate the above assumption (corresponding to the Naive Average Data approach), while also accounting for measurement error described by the sample standard deviation. The data used for this study were obtained from in vitro imaging experiments, processed to yield DOXO intracellular concentrations (expressed in nM). These were organized into three different datasets according to the Naive Average and Naive Pooled approaches.  

For each dataset, the DOXO PK model was identified, allowing the description of DOXO uptake into MM cells, while also considering a pharmacoresistance mechanism regulating drug efflux from the cell. In all analyses, the PK model adequately described the temporal profile of DOXO intracellular concentration.  

Parameter estimates were consistent across the different datasets and precise in terms of coefficient of variation (CV). These results support the conclusion that the proposed PK model robustly describes DOXO uptake and distribution in MM cells. When coupled with a suitable pharmacodynamic model, it represents a useful tool for optimizing DOXO treatment in MM.  

---
