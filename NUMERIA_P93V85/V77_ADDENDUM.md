# Auditoria do adendo V.77

O ZIP recebido tem SHA-256 `32deffe04de7726f3261e2bf643784b93226f3cd2e1ffe3aabfb7bcd75957067`. Os quatro registros do manifesto interno cobrem integralmente o conteúdo, e os dois JSONs anexos são idênticos. O verificador rejeitou um digest de transporte incorreto e a adulteração de um dos JSONs. As constantes públicas da V.77 foram reproduzidas byte a byte a partir dos seus programas históricos e comparadas com o artefato 15554510402. [ZIP recebido](evidence/v77_addendum_source.zip) · [Execução pública da V.77](https://github.com/jbarumby/scicalc/actions/runs/46774707174)

## Reprodução computacional

Em Python normal e com `-O`, passaram os cinco testes públicos da V.77 e as 63 verificações do programa corrigido. A execução usou um diretório de teste montado com o código público da V.77, sua dependência V.76, suas constantes autenticadas e um exemplo regenerado. O conteúdo de cada verificação coincide com o JSON recebido após excluir o caminho local e a contagem de arquivos do manifesto da verificação G7. Os dois ZIPs históricos citados no adendo, o pacote original de nove arquivos e a revisão independente, ficaram indisponíveis para verificação direta nesta etapa. [Resultado e proveniência](evidence/v77_addendum.json)

As comparações racionais do programa corrigido sobrevivem a `-O`. As verificações por amostragem do `mpmath`, a impressão de decimais e os registros de identidades estruturais servem como diagnósticos. A desigualdade de Taylor em C17, por exemplo, segue globalmente de \(|\cos'' x|\le1\), ao passo que a varredura só cobre os argumentos escolhidos. As afirmações C10 e C11 seguem pela derivação explícita das funções correspondentes.

## C2 com arredondamento dirigido

O valor decimal \(0{,}0139026\) corresponde a \(139026/10^7\). O adendo registra que a revisão anterior empregava \(139026/10^{10}\), que é mil vezes menor. Seja \(\Omega=10^7\), \(\eta=8/15\), \(\kappa=\log(17)/\sqrt{17}\) e \(M_{10}=\sum_{q=p^k<17}2\log(p)/\sqrt q\) sobre as dez potências primas da V.77. Usei Arb a 256 bits para encerrar o número

\[
\log\frac{\Omega}{2(22/7)}-\frac{2}{\Omega^2}-\frac1{3\Omega}
-M_{10}-2-\kappa(1+\eta^{-1}).
\]

Essa expressão usa \(22/7>\pi\) e é um minorante da sobra de alta frequência que vem da estimativa de Binet usada na V.77. A expressão excede \(139026/10^7\) por mais que \(3471354184/10^{17}\), aproximadamente \(3{,}47135\times10^{-8}\), com comparação dirigida. [Verificador independente](v77_addendum.py)

## Piso da cabeça antes e depois do débito

Nas hipóteses da V.77 para a largura próxima de 17, seja \(f=p+q\) a decomposição ortogonal na cabeça e na cauda e seja \(z=q+Ep\), com \(\|E\|\le\tau\). As cotas \(0\preceq V\preceq BI\) e duas aplicações de Young dão

\[
\langle Vf,f\rangle\le 2\langle Vp,p\rangle+2B\|q\|^2
\le 2\langle Vp,p\rangle+4B\|z\|^2+4B\tau^2\|p\|^2.
\]

Para \(H(h)=H_{71}-2hPVP-4hB\tau^2I\), a forma dilatada tem minorante \(\langle H(h)p,p\rangle+(\mu-4hB)\|z\|^2\). A condição \(0\le h\le h_{\max}\) garante \(4hB<\mu/2\) pelos valores exatos da V.77. A inversa de \((p,q)\mapsto(p,z)\) tem norma no máximo \(1+\tau\), por ser a identidade mais um operador de norma no máximo \(\tau\).

- Se a cabeça corrigida satisfaz \(H(h)\succeq\alpha_h I\) com \(\alpha_h>0\), a forma tem piso \(\min(\alpha_h,\mu/2)/(1+\tau)^2\). O valor \(\alpha_h\) já incorpora todo o débito da cabeça.
- Se o dado disponível é \(H_{71}\succeq\alpha I\) com \(\alpha>0\), então \(H(h)\succeq[\alpha-2hB(1+2\tau^2)]I\). Escolher \(h\le\min\{h_{\max},\alpha/[4B(1+2\tau^2)],\mu/(8B)\}\) garante \(H(h)\succeq(\alpha/2)I\) e permite aplicar o primeiro caso.

A Gram direcional completa continua fora do cálculo deste adendo. O argumento trata a largura histórica de 17. O cruzamento de 19 e a positividade global no critério de Weil exigem suas próprias cadeias de verificação. [Análise da V.79](../NUMERIA_P93V79_POST_CLOSURE/DIRECTIONAL.md)

## Comandos de reprodução

```bash
python -m pip install -r NUMERIA_P93V40/requirements.txt
python -m NUMERIA_P93V85.v77_addendum --verify NUMERIA_P93V85/evidence/v77_addendum.json
python -O -m NUMERIA_P93V85.v77_addendum --verify NUMERIA_P93V85/evidence/v77_addendum.json
```
