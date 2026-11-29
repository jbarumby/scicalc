# Condições demonstradas e pendentes da P93-V.55

| Condição | Evidência e estado |
| --- | --- |
| Normalização Fourier–Legendre | Identidade de Fourier derivada de Rodrigues, incluindo a fase na mesma paridade e a densidade da banda simétrica. Ensaios dirigidos independentes em graus baixos. |
| Bessel esférica e resto infinito | Cota dirigida de Taylor com resto alternado, propagação do quociente por recorrência e soma geométrica do complemento. Ensaios independentes com \(J_{n+1/2}\) a 8.192 bits na região de transição e nos extremos usados para os cinco postos. |
| Controle analítico GL120 | Limites de Binet para a digama nas elipses de Bernstein, envelopes das duas famílias de painéis e resto após grau 239. O erro por entrada e o erro das colunas explícitas constam no certificado. |
| Separação ortogonal do núcleo de posto baixo | O complemento divide-se em colunas explícitas e cauda restante. A ortogonalidade elimina os produtos mistos entre esses dois subespaços. Os termos mistos entre bandas permanecem no majorante ponderado. |
| Identidade residual e Schur reduzido | A expansão da inversa e a congruência dirigida fornecem condições suficientes em cada posto. A comparação executada verifica 200 e 400 modos por paridade nos postos 0, 4, 8, 16 e 32. |
| Orçamentos exteriores e ordem de Loewner | Cotas racionais das bandas, cordas locais com seus sinais, controle de polo e borda e resto infinito formam a condição de Schur. A dominância da V.55 de posto zero sobre a V.49 foi verificada painel a painel. |
| Integridade histórica | Cinco runs concluídos, sete arquivos ZIP com digest de transporte verificado e hashes de 81 arquivos conferidos. As duas variantes da V.53 têm hashes inventariados na V.55. |
| Déficit espectral e absorção na borda | Os recintos de 1.600 a 4.500 e de 4.500 a \(10^6\), a cota de Binet acima de \(10^6\) e o certificado de absorção de borda foram reproduzidos com Arb em Python `-O`. |
| Retomada intervalar | Gravação atômica dos intervalos diádicos e verificação de contenção em cada entrada restaurada. Os testes cobrem corrupção, metadados incompatíveis, truncamento e recintos simétricos distintos. A execução de 2.500 retomou os recintos de 2.250 sob o SHA-256 autenticado. |
| Cabeça finita de posto zero | Montagem direta em 600 e 800 modos. Transferência exata dos prefixos históricos em 200, 400, 600, 800, 1.000, 1.250, 1.500, 1.750 e 2.000 modos nas duas paridades. |
| Extensão por complemento de Schur | As duas cabeças de 2.250 modos passaram por congruência dirigida. A extensão a 2.500 passou nas duas paridades por complementos de ordem 250, aproveitando os pisos absolutos anteriores. |
| Ampliação da cabeça | As etapas de 2.750, 3.000 e 3.150 modos seguem pendentes. A sequência parte dos recintos autenticados de 2.500 em posto zero, mantendo Arb a 512 bits e GL120. |
| Cruzamento de \(16=2^4\) | Pendente. Após o corte completo, verificar a aplicação das cotas do complemento infinito, dos termos cruzados e da transferência pela borda na janela racional. |
| Hipótese de Riemann | A positividade da forma de Weil na classe global de testes permanece aberta neste trabalho. |

Se um teste matricial ficar inconclusivo, o diagnóstico deve distinguir falha de congruência, largura dos intervalos e insuficiência do minorante. Um testemunho de negatividade exigiria um vetor e um limite superior rigorosamente negativo do quociente da forma em questão. [Prova](PROOF.md) · [Auditoria dirigida](analytic_audit.json) · [Proveniência](evidence/github_actions.json)
