# NUMERIA–RIEMANN P93‑V.89

A V89 certifica a positividade da cabeça suficiente **restrita às doze direções de momentos após remover 600 modos de Legendre**, nas duas paridades. Com o refinamento do bloco 68, os pisos são superiores a 0,02847 no setor par e 0,02893 no ímpar.

- **Proveniência V88.** O ZIP oficial foi preservado, seu SHA‑256 foi conferido e os quatro pisos de Gram foram reavaliados independentemente a partir dos recintos. A cobertura espectral da V86 permanece vinculada à sua evidência anterior. [Proveniência](PROVENANCE.md) · [Auditoria matemática](AUDIT.md)
- **Débito ordinário direto.** A quadratura assinada de 3.416 células, com resto positivo controlado nas outras 33.574, dá cotas espectrais menores que 0,015717 no setor par e 0,015740 no ímpar. A cota V88 de aproximadamente 58,623 era mais de 3.700 vezes maior. [Cálculo e erros](ORDINARY.md)
- **Débito excepcional e demais termos.** O verificador usa matrizes dirigidas para o déficit excepcional e sua correção cruzada, o símbolo regular e a borda. O polo usa o sinal de cada paridade. O teste também paga a correção de Schur exterior. [Débito excepcional](EXCEPTIONAL.md) · [Símbolo, polos e borda](LOW_COUPLINGS.md) · [Teste integrado](HEAD.md)
- **Acoplamentos.** Há recintos assinados e cotas matriciais direcionais para os componentes excepcionais e de baixa frequência. Para o déficit ordinário misto foram verificadas cotas de Loewner. A próxima etapa é fechar os elementos assinados ordinários e o Schur da cabeça conjunta para 200 e 400 modos. [Orçamento misto](HEAD.md)

O cruzamento de 19 da V84 continua preservado. A positividade restrita da V89 é uma condição necessária para o novo minorante de 23. Os pilotos e a montagem completa aguardam o fechamento do acoplamento com Legendre. A Hipótese de Riemann global permanece em aberto.

## Reprodução

```bash
python -m pip install -r NUMERIA_P93V40/requirements.txt scipy==1.17.0
export OPENBLAS_NUM_THREADS=1
sha256sum -c NUMERIA_P93V89/SHA256SUMS
python -m unittest discover -s NUMERIA_P93V89 -t . -v
python -O -m unittest discover -s NUMERIA_P93V89 -t . -v
python -O -m NUMERIA_P93V89.provenance --verify NUMERIA_P93V89/evidence/v88-provenance.json
python -O -m NUMERIA_P93V89.ordinary --verify NUMERIA_P93V89/ordinary.json
python -O -m NUMERIA_P93V89.exceptional NUMERIA_P93V89/evidence/v88.zip --verify NUMERIA_P93V89/exceptional.json
python -O -m NUMERIA_P93V89.low_couplings --verify NUMERIA_P93V89/low_couplings.json
python -O -m NUMERIA_P93V89.low_couplings --mixed-verify NUMERIA_P93V89/low_mixed.json
python -O -m NUMERIA_P93V89.reduced --verify NUMERIA_P93V89/reduced.json
python -O -m NUMERIA_P93V89.mixed --verify NUMERIA_P93V89/mixed.json
python -O -m NUMERIA_P93V89.tradeoff --verify NUMERIA_P93V89/tradeoff.json
```
