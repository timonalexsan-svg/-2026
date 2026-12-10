# -2026

## Расчёт признаков по аминокислотной последовательности

Модуль Python рассчитывает 562 признака на последовательность. AAC даёт 20 долей аминокислот, DPC — 400 долей соседних пар, QSO — 100 компонент, CTDC и CTDT — по 21 компоненте. DPC учитывает перекрывающиеся пары. В CTDT переход между группами учитывается в обоих направлениях. Для QSO используются матрицы Schneider–Wrede и Grantham из propy3. [Bastion6, раздел 2.2 и таблица 1](https://doi.org/10.1093/bioinformatics/bty155), [PyPredT6](https://github.com/survivebycoding/PyPredT6/blob/master/pypredt6.py#L288-L315), [propy3](https://github.com/MartinThoma/propy3).

- [Открыть ноутбук в Google Colab](https://colab.research.google.com/github/timonalexsan-svg/-2026/blob/protein-sequence-features/sequence_feature_analysis.ipynb)
- [CSV с полным набором признаков](protein_sequence_features.csv)

Демонстрационная выборка содержит 76 рибосомных белков *Saccharomyces cerevisiae* S288c, включая 32 белка 40S и 44 белка 60S. Последовательности и аннотации из UniProtKB, выпуск 2026_04, включены в ноутбук для воспроизводимости. [UniProtKB](https://www.uniprot.org/), [CC BY 4.0](https://www.uniprot.org/help/license).

В выборке выявлены семь константных столбцов DPC. Все 42 столбца CTDC и CTDT восстанавливаются из AAC и DPC. PCA сократил 513 оставшихся столбцов до 44 компонент с 90,44% объяснённой дисперсии. В кластеризации Уорда согласие с метками 40S/60S близко к нулю (ARI 0,010).

Для повторения расчёта в Colab запустите все ячейки. В каталоге `results` появятся полный CSV, координаты PCA, таблица проверки признаков и график кластеров.

Для использования модуля отдельно установите его командой `python -m pip install .`.

```python
from protein_features import describe

features = describe("KAAAC")
```
