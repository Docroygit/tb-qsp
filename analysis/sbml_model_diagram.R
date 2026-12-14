#!/usr/bin/env Rscript
# QSP Model Architecture — v5 polished

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
if (length(script_path) > 0) {
  ROOT <- normalizePath(file.path(dirname(script_path), ".."))
} else {
  ROOT <- normalizePath("..")
}
if (!file.exists(file.path(ROOT, "results"))) ROOT <- getwd()
FIGURES <- file.path(ROOT, "results", "figures")
dir.create(FIGURES, showWarnings = FALSE, recursive = TRUE)

cat("=== QSP Model Diagram (v5) ===\n")

dot <- '
digraph TB_QSP {

  graph [
    rankdir=TB
    fontname="Helvetica"
    fontsize=10
    bgcolor="white"
    pad="0.5,0.4"
    nodesep=0.8
    ranksep=0.6
    compound=true
    label=<<B><FONT POINT-SIZE="14">TB QSP Model Architecture</FONT></B>>
    labelloc=t
  ]

  node [fontname="Helvetica" fontsize=9 style=filled]
  edge [fontname="Helvetica" fontsize=7 arrowsize=0.7]

  // ===== RANK 1: REGIMENS (centered) =====
  { rank=same
    r_sp1 [style=invis shape=point width=0]
    HPMZ [label=<<B>HPMZ</B><BR/><FONT POINT-SIZE="7">17 weeks</FONT>> shape=box style="filled,rounded" fillcolor="#FDE8E4" color="#E64B35" penwidth=2 width=1.0]
    HRZE [label=<<B>HRZE</B><BR/><FONT POINT-SIZE="7">26 weeks</FONT>> shape=box style="filled,rounded" fillcolor="#E0F2F7" color="#4DBBD5" penwidth=2 width=1.0]
    r_sp2 [style=invis shape=point width=0]
    r_sp1 -> HPMZ -> HRZE -> r_sp2 [style=invis]
  }

  // ===== RANK 2: DRUGS =====
  { rank=same
    RPT [label="RPT" shape=box fillcolor="#FDE8E4" color="#E64B35" penwidth=1.5 width=0.7]
    MOX [label="MOX" shape=box fillcolor="#FDE8E4" color="#E64B35" penwidth=1.5 width=0.7]
    INH [label="INH" shape=box fillcolor="#EDE8E2" color="#7E6148" penwidth=1.5 width=0.7]
    PZA [label="PZA" shape=box fillcolor="#EDE8E2" color="#7E6148" penwidth=1.5 width=0.7]
    RIF [label="RIF" shape=box fillcolor="#E0F2F7" color="#4DBBD5" penwidth=1.5 width=0.7]
    ETB [label="ETB" shape=box fillcolor="#E0F2F7" color="#4DBBD5" penwidth=1.5 width=0.7]
    RPT -> MOX -> INH -> PZA -> RIF -> ETB [style=invis]
  }

  HPMZ -> RPT [color="#E64B35"]
  HPMZ -> MOX [color="#E64B35"]
  HPMZ -> INH [color="#7E6148"]
  HPMZ -> PZA [color="#7E6148"]
  HRZE -> INH [color="#7E6148"]
  HRZE -> PZA [color="#7E6148"]
  HRZE -> RIF [color="#4DBBD5"]
  HRZE -> ETB [color="#4DBBD5"]

  // ===== RANK 3: PLASMA PK =====
  { rank=same
    pk [label=<<B>Plasma PK</B>> shape=box style="filled,rounded" fillcolor="#FAFAFA" color="grey60" penwidth=1 width=5]
  }
  RPT -> pk [color="grey50"]
  MOX -> pk [color="grey50"]
  INH -> pk [color="grey50"]
  PZA -> pk [color="grey50"]
  RIF -> pk [color="grey50"]
  ETB -> pk [color="grey50"]

  // ===== RANK 4: LESION SITES =====
  { rank=same
    granuloma  [label="Granuloma"  shape=box style="filled,rounded" fillcolor="#D5F0EA" color="#00A087" penwidth=1.5 width=1.2]
    caseum     [label="Caseum"     shape=box style="filled,rounded" fillcolor="#D5F0EA" color="#00A087" penwidth=1.5 width=1.2]
    macrophage [label="Macrophage" shape=box style="filled,rounded" fillcolor="#D5F0EA" color="#00A087" penwidth=1.5 width=1.2]
    granuloma -> caseum -> macrophage [style=invis]
  }

  pk -> granuloma  [color="#00A087"]
  pk -> caseum     [color="#00A087"]
  pk -> macrophage [color="#00A087"]

  // ===== RANK 5: EMAX =====
  { rank=same
    emax [label=<<B>E<SUB>max</SUB> Kill</B>> shape=diamond style=filled fillcolor="#FDEAEA" color="#DC0000" penwidth=2 width=1.6 height=0.7]
  }
  granuloma  -> emax [color="#00A087"]
  caseum     -> emax [color="#00A087"]
  macrophage -> emax [color="#00A087"]

  // ===== RANK 6: TOP ROW BACTERIA =====
  { rank=same
    growth [label="Growth" shape=oval fillcolor="#E8F5EE" color="#91D1C2" penwidth=1.5 width=0.8]
    B_r    [label=<<B>B<SUB>r</SUB></B><BR/><FONT POINT-SIZE="7">Replicating</FONT>>     shape=box style="filled,bold" fillcolor="#D8DEF0" color="#3C5488" penwidth=2 width=1.2 height=0.7]
    B_nr   [label=<<B>B<SUB>nr</SUB></B><BR/><FONT POINT-SIZE="7">Non-replicating</FONT>> shape=box style="filled,bold" fillcolor="#D8DEF0" color="#3C5488" penwidth=2 width=1.2 height=0.7]
    Tcell  [label=<<B>CD4+</B><BR/><FONT POINT-SIZE="7">T cells</FONT>> shape=hexagon fillcolor="#E4E6F2" color="#8491B4" penwidth=1.5]
    growth -> B_r -> B_nr -> Tcell [style=invis]
  }

  // ===== RANK 7: BOTTOM ROW BACTERIA =====
  { rank=same
    sp7 [style=invis shape=point width=0]
    B_i    [label=<<B>B<SUB>i</SUB></B><BR/><FONT POINT-SIZE="7">Intracellular</FONT>>   shape=box style="filled,bold" fillcolor="#D8DEF0" color="#3C5488" penwidth=2 width=1.2 height=0.7]
    B_p    [label=<<B>B<SUB>p</SUB></B><BR/><FONT POINT-SIZE="7">Persister</FONT>>        shape=box style="filled,bold" fillcolor="#D8DEF0" color="#3C5488" penwidth=2 width=1.2 height=0.7]
    Macro  [label=<<B>Activated</B><BR/><FONT POINT-SIZE="7">Macrophages</FONT>> shape=hexagon fillcolor="#E4E6F2" color="#8491B4" penwidth=1.5]
    sp7 -> B_i -> B_p -> Macro [style=invis]
  }

  // Emax -> kill each subpopulation
  emax -> B_r  [color="#DC0000" penwidth=1.5 arrowhead=tee weight=10]
  emax -> B_nr [color="#DC0000" penwidth=1.5 arrowhead=tee weight=10]
  emax -> B_i  [color="#DC0000" penwidth=1.5 arrowhead=tee minlen=2]
  emax -> B_p  [color="#DC0000" penwidth=1.5 arrowhead=tee minlen=2]

  // Growth -> B_r
  growth -> B_r [color="#91D1C2" penwidth=1.5]

  // Subpopulation transitions (bidirectional, subtle)
  B_r  -> B_nr [color="#F5C4B0" dir=both penwidth=0.9 constraint=false]
  B_r  -> B_i  [color="#F5C4B0" dir=both penwidth=0.9]
  B_nr -> B_p  [color="#F5C4B0" dir=both penwidth=0.8 style=dashed]
  B_i  -> B_p  [color="#F5C4B0" dir=both penwidth=0.8 style=dashed constraint=false]

  // Immune -> bacteria (subtle, short horizontal)
  Tcell -> B_r  [color="#B0B8D0" penwidth=0.9 style=dashed constraint=false]
  Tcell -> B_nr [color="#B0B8D0" penwidth=0.8 style=dashed constraint=false]
  Macro -> B_i  [color="#B0B8D0" penwidth=0.8 style=dotted constraint=false]
  Macro -> B_p  [color="#B0B8D0" penwidth=0.7 style=dotted constraint=false]

  // ===== RANK 8: OUTCOMES =====
  { rank=same
    sputum  [label="Sputum\nConversion" shape=box style="filled,rounded" fillcolor="#F5F5F5" color="grey55" width=1.0]
    relapse [label="12-Month\nRelapse"   shape=box style="filled,rounded" fillcolor="#F5F5F5" color="grey55" width=1.0]
    sputum -> relapse [style=invis]
  }

  B_r -> sputum  [color="grey45" style=dashed weight=5]
  B_p -> relapse [color="grey45" style=dashed weight=5]

  // ===== LEGEND (compact, bottom-right) =====
  subgraph cluster_legend {
    label="" style=invis
    graph [margin=5]

    leg [label=<
      <TABLE BORDER="0" CELLBORDER="1" CELLSPACING="0" CELLPADDING="4">
        <TR><TD COLSPAN="2" BGCOLOR="white"><B>Legend</B></TD></TR>
        <TR><TD BGCOLOR="#FDE8E4">&#160;&#160;&#160;</TD><TD BGCOLOR="white" ALIGN="LEFT"><FONT POINT-SIZE="8">HPMZ drugs</FONT></TD></TR>
        <TR><TD BGCOLOR="#E0F2F7">&#160;&#160;&#160;</TD><TD BGCOLOR="white" ALIGN="LEFT"><FONT POINT-SIZE="8">HRZE drugs</FONT></TD></TR>
        <TR><TD BGCOLOR="#EDE8E2">&#160;&#160;&#160;</TD><TD BGCOLOR="white" ALIGN="LEFT"><FONT POINT-SIZE="8">Shared drugs</FONT></TD></TR>
        <TR><TD BGCOLOR="#D5F0EA">&#160;&#160;&#160;</TD><TD BGCOLOR="white" ALIGN="LEFT"><FONT POINT-SIZE="8">Lesion sites</FONT></TD></TR>
        <TR><TD BGCOLOR="#FDEAEA">&#160;&#160;&#160;</TD><TD BGCOLOR="white" ALIGN="LEFT"><FONT POINT-SIZE="8">Drug kill</FONT></TD></TR>
        <TR><TD BGCOLOR="#D8DEF0">&#160;&#160;&#160;</TD><TD BGCOLOR="white" ALIGN="LEFT"><FONT POINT-SIZE="8">Bacterial states</FONT></TD></TR>
        <TR><TD BGCOLOR="#E4E6F2">&#160;&#160;&#160;</TD><TD BGCOLOR="white" ALIGN="LEFT"><FONT POINT-SIZE="8">Immune cells</FONT></TD></TR>
      </TABLE>
    > shape=plaintext]
  }
}
'

cat("DOT:", nchar(dot), "chars\n")

dot_file <- file.path(ROOT, "models", "tb_qsp_model_diagram.dot")
writeLines(dot, dot_file)

svg_file <- file.path(FIGURES, "qsp_model_diagram.svg")
png_file <- file.path(FIGURES, "qsp_model_diagram.png")
pdf_file <- file.path(FIGURES, "qsp_model_diagram.pdf")

dot_cmd <- Sys.which("dot")
if (nchar(dot_cmd) == 0) {
  for (p in c("C:/Program Files/Graphviz/bin/dot.exe",
              "C:/Program Files (x86)/Graphviz/bin/dot.exe")) {
    if (file.exists(p)) { dot_cmd <- p; break }
  }
}

system2(dot_cmd, args = c("-Tsvg", "-o", shQuote(svg_file), shQuote(dot_file)))
system2(dot_cmd, args = c("-Tpng", "-Gdpi=300", "-o", shQuote(png_file), shQuote(dot_file)))
system2(dot_cmd, args = c("-Tpdf", "-o", shQuote(pdf_file), shQuote(dot_file)))
cat("Saved SVG + PNG + PDF\n")
