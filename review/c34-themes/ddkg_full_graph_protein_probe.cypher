// Read-only coverage probe for the pinned Concept/Code DDKG on Hedy.
// The CUI anchors are from the saved export; missing live matches are reported.
UNWIND [
  {symbol:'AURKB', cui:'C1420464'},
  {symbol:'CDCA5', cui:'C1422798'},
  {symbol:'SKA1', cui:'C1540267'},
  {symbol:'ESCO2', cui:'C1539367'}
] AS seed
OPTIONAL MATCH (g:Concept {CUI:seed.cui})
OPTIONAL MATCH (g)-[gp:gene_product_of|has_gene_product]-(p:Concept)
WHERE p <> g AND p.CUI IS NOT NULL AND toUpper(coalesce(gp.SAB,'')) = 'UNIPROTKB'
OPTIONAL MATCH (p)-[:CODE]-(pc:Code {SAB:'UNIPROTKB'})
WITH seed, g, p, collect(DISTINCT CASE WHEN gp IS NOT NULL THEN
  [startNode(gp).CUI,type(gp),endNode(gp).CUI,gp.SAB] END) AS gene_product_edges,
  collect(DISTINCT pc.CODE) AS uniprot_codes
OPTIONAL MATCH (p)-[r]-(endpoint:Concept)
WHERE endpoint <> g AND endpoint <> p AND endpoint.CUI IS NOT NULL
  AND NOT (type(r) IN ['CODE','STY','ISA','PREF_TERM','PT','gene_product_of','has_gene_product'])
  AND NOT toLower(type(r)) STARTS WITH 'coexpression'
  AND NOT toLower(type(r)) STARTS WITH 'inverse_coexpression'
  AND toUpper(coalesce(r.SAB,'')) <> 'MSIGDB'
OPTIONAL MATCH (endpoint)-[:CODE]-(ec:Code)
WITH seed, g, p, gene_product_edges, uniprot_codes, endpoint, r,
  collect(DISTINCT ec.SAB) AS endpoint_code_sabs
WITH seed, g, p, gene_product_edges, uniprot_codes, endpoint, r, endpoint_code_sabs,
  CASE WHEN any(sab IN endpoint_code_sabs WHERE toUpper(sab) IN
       ['GO','REACTOME','CORUM','COMPLEXPORTAL','COMPLEX_PORTAL','WIKIPATHWAYS']) THEN 0 ELSE 1 END AS priority
ORDER BY priority, type(r), endpoint.CUI, r.SAB
RETURN seed.symbol AS seed, g IS NOT NULL AS gene_matched, p.CUI AS protein_cui,
  uniprot_codes, gene_product_edges, count(r) AS second_edges,
  count(DISTINCT endpoint) AS distinct_second_nodes,
  collect(DISTINCT type(r)) AS second_predicates,
  collect(CASE WHEN r IS NOT NULL THEN {
    subject_cui:startNode(r).CUI, predicate:type(r), object_cui:endNode(r).CUI,
    relationship_sab:r.SAB, endpoint_cui:endpoint.CUI,
    endpoint_code_sabs:endpoint_code_sabs, pmid:r.pmid, evidence_id:r.evidence_id
  } END)[..12] AS second_edge_examples
ORDER BY seed, protein_cui;
