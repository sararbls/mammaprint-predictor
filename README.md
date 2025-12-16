# Predictor Sustitutivo de MammaPrint para Cáncer de Mama Luminal (ER+)

## 📋 Descripción del Proyecto

Este proyecto implementa un **predictor sustitutivo de MammaPrint** utilizando datos de expresión génica de RNA-Seq procedentes del **TCGA (The Cancer Genome Atlas)**. El objetivo es clasificar pacientes con cáncer de mama luminal (ER+) en categorías de **bajo riesgo** y **alto riesgo** de recurrencia mediante algoritmos de machine learning.

MammaPrint es una prueba genómica de 70 genes utilizada clínicamente para evaluar el riesgo de recurrencia en cáncer de mama. Este proyecto busca replicar y validar esa capacidad predictiva utilizando modelos de aprendizaje automático entrenados con datos públicos del TCGA.

---

## 🎯 Objetivos

1. **Preprocesar y filtrar** datos de expresión génica y características clínicas
2. **Calcular el riesgo MammaPrint** utilizando el paquete `genefu`
3. **Entrenar modelos de clasificación** para predecir el riesgo de recurrencia
4. **Comparar el rendimiento** de diferentes algoritmos de ML
5. **Identificar genes clave** para la predicción del riesgo

---

## 📊 Dataset

- **Fuente**: TCGA-BRCA (The Cancer Genome Atlas - Breast Cancer)
- **Tipo de datos**: RNA-Seq normalizados
- **Muestras**: Pacientes con cáncer de mama luminal (ER+ por inmunohistoquímica)
- **Variables**: ~17,500 genes de expresión (reducidos a ~12,264 tras filtrado)
- **Variable objetivo**: 
  - **Clasificación**: Riesgo MammaPrint (0 = Bajo, 1 = Alto)
  - **Regresión**: Score continuo de MammaPrint
- **Disponibilidad de datos**:  
  👉 [Descargar datos (Google Drive)](https://drive.google.com/drive/folders/1UFRPnhb92WW2cFwN6snV5pYA_4zkKpTC?usp=drive_link)

> ⚠️ Los datos y modelos no se incluyen en este repositorio debido a limitaciones de tamaño.
> Por favor, descárguelos desde el enlace y colóquelos en las carpetas correspondientes.


---

## 🔧 Tecnologías y Librerías

### Lenguaje
- **R** (>= 4.0)

### Principales paquetes utilizados
```r
library(AnnotationDbi)    # Anotación de genes
library(org.Hs.eg.db)     # Base de datos de genes humanos
library(genefu)           # Cálculo de MammaPrint
library(caret)            # Entrenamiento y evaluación de modelos
library(limma)            # Análisis de expresión diferencial
library(randomForest)     # Random Forest
library(gbm)              # Gradient Boosting Machine
library(kernlab)          # Support Vector Machine
library(MLeval)           # Evaluación de modelos
library(ggplot2)          # Visualización
```

---

## 📁 Estructura del Proyecto

```
📦 mammaprint-predictor/
│
├── 📂 data/                            # Datos originales
│   ├── clinical_info_TCGA-BRCA_filtered.tsv  # Información clínica filtrada
│   └── data_norm.tsv                   # Datos de expresión normalizados
│
├── 📂 processed_data/                  # Datos procesados
│   ├── clinical_info_MammaPrint.rds    # Datos clínicos con riesgo MP (formato R)
│   ├── clinical_info_TCGA-BRCA_MammaPrintInfo.tsv  # Datos clínicos con riesgo MP
│   ├── filteredMat_MammaPrint.rds      # Matriz de expresión procesada (formato R)
│   ├── matriz4ML_MammaPrint.tsv        # Matriz de expresión procesada
│   └── riesgo_MammaPrint.rds           # Variable de riesgo (formato R)
│
├── 📂 models/                          # Modelos entrenados y resultados
│   ├── 📂 gbm/                         # Gradient Boosting Machine
│   │   ├── gbm_classpreds.rds          # Predicciones de clase
│   │   ├── gbm_confusionMatrix.rds     # Matriz de confusión
│   │   └── gbm_model.rds               # Modelo entrenado
│   │
│   ├── 📂 lm/                          # Regresión Lineal
│   │   ├── lm_model.rds                # Modelo entrenado
│   │   └── lm_probpreds.rds            # Predicciones continuas
│   │
│   ├── 📂 rf/                          # Random Forest
│   │   ├── rf_classpreds.rds           # Predicciones de clase
│   │   ├── rf_confusionMatrix.rds      # Matriz de confusión
│   │   └── rf_model.rds                # Modelo entrenado
│   │
│   └── 📂 svm/                         # Support Vector Machine
│       ├── svm_classpreds.rds          # Predicciones de clase
│       ├── svm_confusionMatrix.rds     # Matriz de confusión
│       └── svm_model.rds               # Modelo entrenado
│
├── 📄 LICENSE.md                       # Licencia del proyecto
├── 📄 preprocess.Rmd                   # Preprocesamiento y análisis exploratorio
├── 📄 README.md                        # Este archivo
└── 📄 train_and_eval.Rmd               # Entrenamiento y evaluación de modelos
```

---

## 🚀 Instalación y Uso

### 1. Clonar el repositorio
```bash
git clone https://github.com/tu-usuario/mammaprint-predictor.git
cd mammaprint-predictor
```

### 2. Instalar dependencias en R
```r
install.packages(c("caret", "randomForest", "gbm", "kernlab", 
                   "ggplot2", "MLeval", "reshape2"))

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("AnnotationDbi", "org.Hs.eg.db", "genefu", "limma"))
```

### 3. Ejecutar el preprocesamiento
Abre `preprocess.Rmd` en RStudio y ejecuta todos los chunks. Este script:
- Filtra muestras ER+
- Anota genes con IDs Entrez
- Calcula el riesgo MammaPrint
- Identifica genes diferencialmente expresados
- Elimina variables con baja varianza y alta correlación

### 4. Entrenar y evaluar modelos
Abre `train_and_eval.Rmd` en RStudio y ejecuta todos los chunks. Este script:
- Particiona los datos (70% entrenamiento, 30% validación)
- Entrena 4 modelos diferentes
- Evalúa el rendimiento con métricas múltiples
- Genera visualizaciones y matrices de confusión

---

## 🤖 Modelos Implementados

### 1. **Random Forest (RF)**
- **Hiperparámetro**: `mtry` (número de variables por split)
- **Valores probados**: 5, 25, 50, 75, 100
- **Mejor configuración**: `mtry = 50`
- **Validación**: 10-fold CV con 3 repeticiones

### 2. **Gradient Boosting Machine (GBM)**
- **Hiperparámetros**: 
  - `n.trees`: 50, 100, 200
  - `interaction.depth`: 1, 3, 5
  - `shrinkage`: 0.01, 0.1
- **Mejor configuración**: `n.trees=50, depth=1, shrinkage=0.1`
- **Validación**: 10-fold CV

### 3. **Support Vector Machine (SVM)**
- **Kernel**: Lineal
- **Hiperparámetro**: `C` (penalización)
- **Valores probados**: 0.01, 0.1, 1, 5, 10, 15, 100
- **Mejor configuración**: `C = 1`
- **Validación**: 10-fold CV

### 4. **Regresión Lineal con PCA**
- **Preprocesamiento**: PCA para reducción de dimensionalidad
- **Objetivo**: Predecir score continuo de MammaPrint
- **Validación**: 10-fold CV con 3 repeticiones

---

## 📈 Resultados

### Comparación de Modelos de Clasificación

| Modelo | Precisión | Kappa | AUC-ROC | Sensibilidad | Especificidad | F1-score |
|--------|-----------|-------|---------|--------------|---------------|----------|
| **RF** | 84.14% | 0.6423 | 0.93 | 94.41% | 66.67% | 0.8824 |
| **GBM** | 87.22% | 0.7184 | 0.94 | 93.70% | 76.20% | 0.9024 |
| **SVM** | **88.55%** | **0.7519** | **0.94** | 92.31% | **82.14%** | **0.9103** |

### Modelo de Regresión Lineal

| Métrica | Valor |
|---------|-------|
| **RMSE** | 0.0584 |
| **R²** | 0.875 |
| **MAE** | 0.0432 |

### 🏆 Mejor Modelo: **Support Vector Machine (SVM)**
- ✅ Mayor precisión (88.55%)
- ✅ Mejor balance sensibilidad-especificidad
- ✅ Kappa más alto (0.7519)
- ✅ AUC-ROC de 0.94

---

## 🧬 Genes Más Importantes

Los genes identificados como más relevantes para la predicción incluyen:

### Random Forest
1. **KIF13B** - Transporte celular
2. **GMPS** - Síntesis de nucleótidos
3. **CCNE1** - Regulación del ciclo celular

### Gradient Boosting Machine
1. **CCNE1** - Ciclo celular (altamente relevante)
2. **FANCA** - Reparación de ADN
3. **CDC6** - Replicación de ADN

Estos genes están involucrados en **proliferación celular, ciclo celular y replicación de ADN**, procesos críticos en el desarrollo del cáncer de mama.

---

## 📊 Visualizaciones Generadas

El proyecto genera múltiples visualizaciones:
- **Boxplots**: Expresión de genes top por grupo de riesgo
- **Density plots**: Distribución de expresión génica
- **Scatter plots**: Correlación entre expresión y score de riesgo
- **Curvas ROC**: Capacidad discriminativa de los modelos
- **Matrices de confusión**: Rendimiento en clasificación
- **Gráficos de importancia**: Variables más relevantes
- **Gráficos de hiperparámetros**: Optimización de modelos

---

## 🔬 Metodología

### Preprocesamiento
1. Filtrado de muestras ER+ por IHC
2. Anotación de genes con IDs Entrez
3. Eliminación de genes sin anotación
4. Cálculo de riesgo MammaPrint con `gene70()`
5. Eliminación de variables con varianza cero/casi cero
6. Filtrado de correlaciones altas (>0.75)

### Entrenamiento
1. Partición estratificada 70/30
2. Normalización (centrado y escalado)
3. Validación cruzada repetida
4. Optimización de hiperparámetros
5. Selección con estrategias `oneSE`, `tolerance` y `best`

### Evaluación
- Accuracy, Kappa, F1-score
- Sensibilidad y Especificidad
- Curvas ROC y AUC
- Matrices de confusión
- RMSE, R², MAE (regresión)

---

## 💡 Conclusiones

1. **SVM lineal** ofrece el mejor balance entre precisión y generalización
2. **GBM** es una excelente alternativa con rendimiento similar
3. Los modelos logran **AUC > 0.93**, indicando alta capacidad predictiva
4. **CCNE1** emerge como gen clave en múltiples modelos
5. El enfoque de ML puede replicar eficazmente la clasificación de MammaPrint

---

## 🚧 Mejoras Futuras

- [ ] Implementar SVM con kernel radial (`svmRadial`)
- [ ] Explorar optimización bayesiana de hiperparámetros
- [ ] Probar ensambles de modelos (stacking)
- [ ] Validación en cohortes independientes
- [ ] Análisis de vías biológicas (pathway enrichment)
- [ ] Ajuste de umbrales de clasificación personalizados
- [ ] Reducción de características basada en importancia

---

## 📄 Licencia

Este proyecto se distribuye bajo licencia MIT. Ver `LICENSE` para más detalles.

---

## 👥 Autor

**Sara Robles López**  
Universidad Europea de Madrid

---

## 📚 Referencias

- TCGA Research Network: https://www.cancer.gov/tcga
- Genefu package: https://bioconductor.org/packages/genefu/

---

## 🙏 Agradecimientos

- The Cancer Genome Atlas (TCGA) por proporcionar los datos
- Bioconductor por las herramientas de análisis genómico
- Comunidad R por los paquetes de machine learning

---

## 📧 Contacto

Para preguntas o colaboraciones, por favor abre un *issue* en este repositorio.

---

⭐ Si este proyecto te resulta útil, considera darle una estrella en GitHub!