# Histórico da M195

## Base M194

[`f5a53e0`](https://github.com/jbarumby/scicalc/commit/f5a53e0bf40bbab05e08a3296c5ba2500b86f52c)
certifica a janela física até 1,65 e acrescenta $2^{-587}$ à
semilargura por semigrupo. A auditoria conservou os arquivos históricos.

## Primeiro ensaio

[`1cf2b12`](https://github.com/jbarumby/scicalc/commit/1cf2b129b34c6c6715de5641730256b7798ffa5e)
implementou a montagem, a calibração dos cortes e o Schur escalar.
A [execução dos quatro setores](https://github.com/jbarumby/scicalc/actions/runs/52522998094)
certificou 1,68. Em 1,69 registrou vetores de obstrução do minorante
nos índices 55 e 34.

## Ensaio ampliado

[`0e4d788`](https://github.com/jbarumby/scicalc/commit/0e4d78855d1a1c929da8857df3885f4677608e18)
preservou os quatro primeiros registros e acrescentou o perfil
2048/512 em 1,69. A [execução de seis setores](https://github.com/jbarumby/scicalc/actions/runs/52612393491)
reproduziu os quatro primeiros arquivos e certificou os dois restantes.
O caso par precisou de uma segunda fatoração em 1792 bits.

## Integração

* Publicação dos recintos de Schur, dos custos direcionais e dos dois
  limites físicos nos polinômios de diagnóstico.
* Extensão local de borda, obstrução à regra global com expoente dois
  e amostragem condicional com um teste gaussiano explícito.
* Prova alternativa da taxa de crescimento, critério em centros primos,
  varredura até 13 e auditoria parcial da ponte S30.
* Manifesto, testes em Python normal e otimizado e comparação integral
  dos nove registros no GitHub Actions, conservando os trabalhos anteriores.
