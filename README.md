# eoo-aoo-js

Porte em JavaScript, para o navegador, do cálculo de **EOO** (extensão de ocorrência) e **AOO** (área de
ocupação) do [go-iucn-eoo-aoo](https://github.com/lsbjordao/go-iucn-eoo-aoo) 0.2.0. Usado pelos mapas
interativos da Lista Vermelha de Minas Gerais para recalcular EOO/AOO na própria página quando a equipe
exclui ou move registros.

Mesmo método da biblioteca: coordenadas únicas; LAEA local no elipsoide WGS84 centrada na média esférica
(CEA da IUCN, ESRI:54034, quando algum ponto passa de 80° do centro), pelas fórmulas do PROJ; casco convexo
com predicado de orientação exato; área planar como no GDAL; EOO nunca menor que a AOO; AOO em células de
2 km com a busca exata da origem da grade por translação (amostrada 10×10 acima do limite de trabalho).
Sem dependências; não envia dados para lugar nenhum.

## Uso

```html
<script src="https://cdn.jsdelivr.net/gh/Grupo-Biocev/eoo-aoo-js@v1.0.0/eoo_aoo.js"
        integrity="sha384-QAzxPhFo0mSfCwzs6VmjIZIvFGNXlQBZ9k+B7hv7UcteX/9fhJwzD1F7f/uP40r0"
        crossorigin="anonymous"></script>
<script>
  const r = EooAoo.calcularEooAoo([[-43.94, -19.92], [-44.3, -21.5], [-42.9, -20.8]], 'local-laea', 'iucn-cea');
  // r.eoo_km2, r.eoo_bruto_km2, r.eoo_status, r.aoo_km2, r.aoo_celulas, r.aoo_busca, r.projecao,
  // r.modo_reserva, r.casco (GeoJSON do casco em WGS84, para desenhar) ou r.erro
</script>
```

Em Node: `const {calcular, calcularEooAoo} = require('./eoo_aoo.js')`. `calcular(coords, projecao)` usa uma
projeção (`local-laea` ou `iucn-cea`) e lança erro onde a biblioteca lança; `calcularEooAoo(coords, principal,
reserva)` tenta a principal e, se falhar, a reserva. As coordenadas são `[longitude, latitude]` em WGS84; no
máximo 100.000.

## Conferência com a biblioteca

Comparado com o go-iucn-eoo-aoo em 9.012 conjuntos reais de ocorrências (fauna da Lista Vermelha de MG; total,
MG e fora de MG), nas duas projeções: 17.795 comparações. AOO (nº de células), status do EOO, modo da grade e
erros iguais em todas; EOO de avaliação igual em todas (maior diferença relativa do EOO bruto: 2,4 × 10⁻⁸, em
cascos de menos de 0,005 km², que a regra substitui pela AOO). Também conferido com o executável `eoo-aoo` em
casos de borda: 1 e 2 pontos, colineares, pontos na linha da grade, equador, antimeridiano, distribuição
continental e busca amostrada.

O valor de referência continua sendo o da biblioteca. Este porte serve para ver, na hora, o efeito de uma
alteração; a mudança oficial passa pelo pipeline com o go-iucn-eoo-aoo.

## Versões

Cada versão é uma tag imutável (`v1.0.0`, …), usada com o hash SRI correspondente. Se a biblioteca mudar,
o porte é revalidado antes de uma nova tag.

## Licença

MIT. Ver [LICENSE](LICENSE).
