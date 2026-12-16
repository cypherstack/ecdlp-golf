%% deadmath-paper.cls -- Dead Math Society mathematical research paper class.
%%
%% LuaLaTeX only. Features a SHA-256-seeded formal-eyes Cypher Stack cellular-
%% automata emblem in black, grey, red, and yellow, distinct outer-margin stepped
%% cellular-automata marginalia, and CA-spined mathematical environments.
%%
%% Preamble metadata:
%%   \title{...}              \shorttitle{...}
%%   \author{...}             \affiliation{...}        \email{...}
%%   \date{...}               \dmsseries{...}          \dmsnumber{...}
%%   \dmsmsc{...}             \dmskeywords{...}        \dmshash{auto|<64-hex>}
%%
%% Body:
%%   \maketitle
%%   \begin{dmsabstract} ... \end{dmsabstract}
%%   theorem, proposition, corollary, lemma, definition, assumption, conjecture, remark, proof
%%   \begin{leanbox}[Display Title]{Lean.Module.Path} ... \end{leanbox}
\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{deadmath-paper}[2026/12/15 v1.0 Dead Math Society research paper class]

\ifdefined\directlua\else
  \ClassError{deadmath-paper}{This class requires LuaLaTeX}{Compile with lualatex or latexmk -pdflua.}\fi

\DeclareOption*{\PassOptionsToClass{\CurrentOption}{article}}
\ProcessOptions\relax
\LoadClass[10pt]{article}

%% ------------------------------------------------------------------ math and fonts
\RequirePackage{amsmath}
\RequirePackage{amssymb}
\RequirePackage{amsthm}
\RequirePackage{mathtools}
\RequirePackage{fontspec}
\RequirePackage{unicode-math}

\IfFontExistsTF{TeX Gyre Pagella}
  {\setmainfont{TeX Gyre Pagella}}{\setmainfont{Latin Modern Roman}}
\IfFontExistsTF{TeX Gyre Heros}
  {\setsansfont{TeX Gyre Heros}}{\setsansfont{Latin Modern Sans}}
\IfFontExistsTF{IBM Plex Mono}
  {\setmonofont{IBM Plex Mono}[Scale=0.84]}{\setmonofont{Latin Modern Mono}[Scale=0.90]}
\IfFontExistsTF{TeX Gyre Pagella Math}
  {\def\dm@mathfont{TeX Gyre Pagella Math}}{\def\dm@mathfont{Latin Modern Math}}
\setmathfont{\dm@mathfont}
\IfFontExistsTF{STIXTwoMath-Regular.otf}{%
  \setmathfont{STIXTwoMath-Regular.otf}[range={%
    "27C5,"27C6,"2983,"2984,"298B,"298C,"22D4,"25B8,"25B9}]
  \setmathfont{\dm@mathfont}[range={}]}{}

\RequirePackage[protrusion=true,expansion=false]{microtype}

%% ------------------------------------------------------------------ colors
\RequirePackage{xcolor}
\definecolor{dmoxblood}{HTML}{991B1B}     % deep true red (primary red accent)
\definecolor{dmmaroon}{HTML}{B91C1C}      % mid true red (secondary red accent)
\definecolor{dmcrimson}{HTML}{DC2626}     % vivid red highlight
\definecolor{dmink}{HTML}{141417}         % jet black body ink (matches logo greys[1])
\definecolor{dmslate}{HTML}{52525B}       % neutral charcoal-slate grey secondary ink
\definecolor{dmbone}{HTML}{F4F4F5}        % clean cool light grey
\definecolor{dmbonewarm}{HTML}{F8F8F9}    % crisp pearl-grey theorem & abstract ground
\definecolor{dmashground}{HTML}{F2F2F4}   % clean neutral ash-grey definition ground
\definecolor{dmgoldground}{HTML}{FEFCE8}  % soft pale yellow conjecture ground
\definecolor{dmleanground}{HTML}{F4F4F6}  % crisp neutral grey leanbox ground
\definecolor{dmrule}{HTML}{D4D4D8}        % neutral silver-grey hairline & box frame
\definecolor{dmgold}{HTML}{CA8A04}        % readable golden yellow accent
\color{dmink}

%% ------------------------------------------------------------------ page geometry
%% Right margin is 27mm to leave generous breathing room beside the outer-edge CA frieze.
\RequirePackage[letterpaper,top=19mm,bottom=19mm,left=24mm,right=27mm,
  headheight=21pt,headsep=5mm,footskip=9mm]{geometry}
\setlength\parindent{1.3em}
\setlength\parskip{0.18\baselineskip plus 1pt minus 0.5pt}
\linespread{1.03}
\widowpenalty=10000
\clubpenalty=10000
\emergencystretch=1.2em

\RequirePackage{needspace}
\RequirePackage{booktabs}
\RequirePackage{tabularx}
\RequirePackage{array}
\RequirePackage{enumitem}
\RequirePackage{tikz}
\RequirePackage{eso-pic}
\RequirePackage{fancyhdr}
\RequirePackage{lastpage}
\RequirePackage{titlesec}
\RequirePackage[most]{tcolorbox}

%% ------------------------------------------------------------------ Lua module loader
%% Automatically locate lua/ beside deadmath-paper.cls so compiling from examples/
%% needs only TEXINPUTS=..: (and also honors LUAINPUTS if set).
\directlua{
  local cls = kpse.find_file("deadmath-paper.cls", "tex")
  if cls then
    local dir = cls:gsub("[^/]*$", "")
    table.insert(package.searchers, 2, function(name)
      local f = dir .. "lua/" .. name .. ".lua"
      if lfs.isfile(f) then return loadfile(f) end
      return "no file " .. f
    end)
  end
  DMSHA  = require("deadmath_sha256")
  DMART  = require("deadmath_firstpage_art")
  DMMARG = require("deadmath_marginalia")
}

%% ------------------------------------------------------------------ metadata & SHA-256
\def\dm@title{Untitled Manuscript}
\def\dm@shorttitle{}
\def\dm@author{}
\def\dm@affiliation{}
\def\dm@email{}
\def\dm@date{\today}
\def\dm@series{Research Preprint}
\def\dm@number{}
\def\dm@msc{}
\def\dm@keywords{}
\def\dm@hashopt{auto}
\def\dm@resolvedhash{}

\renewcommand\title[1]{\def\dm@title{#1}}
\newcommand\shorttitle[1]{\def\dm@shorttitle{#1}}
\renewcommand\author[1]{\def\dm@author{#1}}
\newcommand\affiliation[1]{\def\dm@affiliation{#1}}
\newcommand\email[1]{\def\dm@email{#1}}
\renewcommand\date[1]{\def\dm@date{#1}}
\newcommand\dmsseries[1]{\def\dm@series{#1}}
\newcommand\dmsnumber[1]{\def\dm@number{#1}}
\newcommand\dmsmsc[1]{\def\dm@msc{#1}}
\newcommand\dmskeywords[1]{\def\dm@keywords{#1}}
\newcommand\dmshash[1]{\def\dm@hashopt{#1}}

\newcommand\dmshashfull{\directlua{tex.sprint(DMART.current_hash())}}
\newcommand\dmshashshort{\directlua{tex.sprint(DMSHA.short(DMART.current_hash()))}}

\AtBeginDocument{%
  \directlua{
    local h, src = DMART.init({ hash = "\luaescapestring{\dm@hashopt}" })
    texio.write_nl("log", "[deadmath-paper] SHA-256 (" .. tostring(src) .. "): " .. h)
  }%
  \ifx\dm@shorttitle\@empty
    \let\dm@shorttitle\dm@title
  \fi
}

%% ------------------------------------------------------------------ page background CA (Page 1 only)
\newif\ifdm@firstpage \dm@firstpagetrue
\AddToShipoutPictureBG{%
  \AtPageLowerLeft{%
    \ifdm@firstpage
      \global\dm@firstpagefalse
      \hbox{\directlua{DMMARG.draw_firstpage_frame(\number\dimexpr\paperwidth\relax, \number\dimexpr\paperheight\relax)}}%
    \fi
  }%
}

%% ------------------------------------------------------------------ headers & footers
\fancypagestyle{dmfirst}{%
  \fancyhf{}%
  \renewcommand\headrulewidth{0pt}%
  \renewcommand\footrulewidth{0.4pt}%
  \renewcommand\footrule{\hbox to\headwidth{\color{dmrule}\leaders\hrule height \footrulewidth\hfill}}%
  \fancyfoot[L]{{\sffamily\fontsize{7.2}{9}\selectfont\color{dmslate}%
    MANUSCRIPT SHA-256\enspace}%
    {\ttfamily\fontsize{6.8}{9}\selectfont\color{dmoxblood}\dmshashfull}}%
  \fancyfoot[R]{{\sffamily\fontsize{7.5}{9}\selectfont\color{dmslate}%
    \thepage\ /\ \pageref*{LastPage}}}%
}

\fancypagestyle{dminterior}{%
  \fancyhf{}%
  \renewcommand\headrulewidth{0.4pt}%
  \renewcommand\headrule{\hbox to\headwidth{\color{dmrule}\leaders\hrule height \headrulewidth\hfill}}%
  \renewcommand\footrulewidth{0pt}%
  \fancyhead[L]{{\sffamily\fontsize{7.8}{10}\selectfont\bfseries\color{dmoxblood}%
    CYPHER STACK'S DEAD MATH SOCIETY}}%
  \fancyhead[R]{\ifx\dm@number\@empty\else{\sffamily\fontsize{7.8}{10}\selectfont\color{dmslate}\dm@number}\fi}%
  \fancyfoot[L]{{\ttfamily\fontsize{7.0}{9}\selectfont\color{dmslate}sha256:\dmshashshort}}%
  \fancyfoot[R]{{\sffamily\fontsize{8.0}{10}\selectfont\color{dmoxblood}\bfseries\thepage}%
    {\sffamily\fontsize{7.8}{10}\selectfont\color{dmslate}\ /\ \pageref*{LastPage}}}%
}
\pagestyle{dminterior}

%% ------------------------------------------------------------------ title block & emblem
\newcommand\dms@skullemblem[1]{%
  \raisebox{0pt}[#1][0pt]{\hbox to #1{\directlua{DMART.draw_emblem_box(#1)}\hfil}}%
}

\renewcommand\maketitle{%
  \thispagestyle{dmfirst}%
  \begingroup
  \setlength\parindent{0pt}%
  \def\and{\unskip\enspace\textperiodcentered\enspace\ignorespaces}%
  %% Top masthead bar
  {\sffamily\fontsize{8.2}{10}\selectfont
    {\bfseries\color{dmoxblood}\addfontfeature{LetterSpace=8}CYPHER STACK'S DEAD MATH SOCIETY}%
    \hfill
    {\color{dmslate}\dm@series\ifx\dm@number\@empty\else\enspace\textbar\enspace\textbf{\color{dmmaroon}\dm@number}\fi}}\par
  \vspace{1.4mm}%
  {\color{dmoxblood}\hrule height 1.0pt}%
  \vspace{3.5mm}%
  %% Asymmetric header: title/authors on the left, SHA-256 Cypher Stack emblem on the right
  \noindent
  \begin{minipage}[c]{\dimexpr\textwidth-36mm\relax}
    \raggedright
    {\fontsize{17.5}{21.5}\selectfont\bfseries\color{dmink}\dm@title\par}%
    \vspace{2.6mm}%
    \ifx\dm@author\@empty\else
      {\fontsize{10.5}{13}\selectfont\sffamily\color{dmoxblood}\dm@author\par}%
    \fi
    \ifx\dm@affiliation\@empty\else
      \vspace{1.0mm}%
      {\fontsize{8.8}{11}\selectfont\itshape\color{dmslate}\dm@affiliation\par}%
    \fi
    \ifx\dm@email\@empty\else
      \vspace{0.5mm}%
      {\ttfamily\fontsize{8.0}{10}\selectfont\color{dmslate}\dm@email\par}%
    \fi
    \vspace{1.8mm}%
    {\sffamily\fontsize{8.0}{10}\selectfont\color{dmslate}\dm@date
      \enspace\textbar\enspace
      \texttt{\fontsize{7.5}{10}\selectfont\color{dmmaroon}sha256:\dmshashshort}\par}%
  \end{minipage}%
  \hfill
  \begin{minipage}[c]{32mm}
    \centering
    \raisebox{0pt}[30mm][0pt]{\hbox to 30mm{\directlua{DMART.draw_emblem_box(3.0)}\hfil}}%
  \end{minipage}\par
  \vspace{3.0mm}%
  {\color{dmrule}\hrule height 0.5pt}%
  \vspace{3.5mm}%
  \endgroup
}

%% ------------------------------------------------------------------ abstract box
\newenvironment{dmsabstract}{%
  \par\begingroup\setlength\parindent{0pt}%
  \begin{tcolorbox}[
    enhanced,
    colback=dmbonewarm,
    colframe=dmrule,
    boxrule=0.4pt,
    borderline west={2.2pt}{0pt}{dmoxblood},
    arc=1pt,
    left=4.5mm, right=4.5mm, top=2.6mm, bottom=2.6mm,
    before skip=1mm, after skip=3.2mm,
  ]%
  {\sffamily\fontsize{8.2}{10}\selectfont\bfseries\color{dmoxblood}%
    \addfontfeature{LetterSpace=6}ABSTRACT}\par\vspace{1.2mm}%
  \fontsize{9.2}{12.2}\selectfont\noindent\ignorespaces
}{%
  \par
  \ifx\dm@msc\@empty\else
    \vspace{1.8mm}%
    {\sffamily\fontsize{7.8}{10}\selectfont{\bfseries\color{dmmaroon}MSC 2020:\enspace}{\color{dmslate}\dm@msc}\par}%
  \fi
  \ifx\dm@keywords\@empty\else
    \vspace{0.5mm}%
    {\sffamily\fontsize{7.8}{10}\selectfont{\bfseries\color{dmmaroon}Keywords:\enspace}{\color{dmslate}\dm@keywords}\par}%
  \fi
  \end{tcolorbox}%
  \endgroup\par
}

%% ------------------------------------------------------------------ section headings
\titleformat{\section}
  {\Needspace{5\baselineskip}\raggedright\sffamily\bfseries\fontsize{12.5}{15.5}\selectfont\color{dmink}}
  {\color{dmoxblood}\thesection\hspace{2.8mm}}{0pt}{}
\titlespacing*{\section}{0pt}{4.2mm plus 1.2mm minus 0.8mm}{1.8mm}

\titleformat{\subsection}
  {\Needspace{4\baselineskip}\raggedright\sffamily\bfseries\fontsize{10.5}{13.5}\selectfont\color{dmink}}
  {\color{dmmaroon}\thesubsection\hspace{2.4mm}}{0pt}{}
\titlespacing*{\subsection}{0pt}{3.8mm plus 1mm minus 0.5mm}{1.4mm}

\titleformat{\subsubsection}[runin]
  {\sffamily\bfseries\normalsize\color{dmoxblood}}{\thesubsubsection\hspace{1.8mm}}{0pt}{}[.]
\titlespacing*{\subsubsection}{0pt}{2.2mm}{0.5em}

%% ------------------------------------------------------------------ lists & tables
\setlist{itemsep=0.18\baselineskip,topsep=0.25\baselineskip,parsep=0pt}
\setlist[itemize]{label={\color{dmoxblood}\rule[0.35ex]{0.5ex}{0.5ex}},leftmargin=5mm}
\renewcommand\arraystretch{1.2}
\setlength\aboverulesep{0.5ex}
\setlength\belowrulesep{0.5ex}
\newcolumntype{Y}{>{\raggedright\arraybackslash}X}

%% ------------------------------------------------------------------ CA-spined math environments
\newcounter{dm@boxseq}

%% Reusable tcolorbox style with unified Corner-Brackets (Open Center) CA margin.
\tcbset{
  dmcaspine/.style n args={2}{
    enhanced,
    breakable,
    colback=#1,
    colframe=dmrule,
    boxrule=0.35pt,
    arc=0.8pt,
    left=6.4mm, right=4.0mm, top=2.2mm, bottom=2.2mm,
    before skip=2.4mm plus 0.8mm minus 0.4mm,
    after skip=2.4mm plus 0.8mm minus 0.4mm,
    code={\stepcounter{dm@boxseq}},
    underlay={%
      \begin{tcbclipinterior}
        \pgfpointdiff{\pgfpointanchor{frame}{south west}}{\pgfpointanchor{frame}{north west}}%
        \pgfgetlastxy{\dm@barw}{\dm@barh}%
        \node[anchor=south west, inner sep=0pt, outer sep=0pt] at (frame.south west) {%
          \raisebox{0pt}[\dm@barh][0pt]{\hbox to 3.6mm{%
            \directlua{DMMARG.draw_box_bar(\number\dimexpr3.6mm\relax, \number\dimexpr\dm@barh\relax, "#2", \number\value{dm@boxseq})}\hfil}}};
      \end{tcbclipinterior}
    },
  },
}

%% Custom amsthm styles matching the Dead Math Society typography.
\newtheoremstyle{dmtheorem}
  {0pt}{0pt}
  {\itshape}{}
  {\sffamily\bfseries\color{dmoxblood}}{.}{0.55em}
  {\thmname{#1}\thmnumber{ #2}\thmnote{\normalfont\sffamily\color{dmslate}\ (#3)}}

\newtheoremstyle{dmdefinition}
  {0pt}{0pt}
  {\normalfont}{}
  {\sffamily\bfseries\color{dmink}}{.}{0.55em}
  {\thmname{#1}\thmnumber{ #2}\thmnote{\normalfont\sffamily\color{dmslate}\ (#3)}}

\newtheoremstyle{dmconjecture}
  {0pt}{0pt}
  {\itshape}{}
  {\sffamily\bfseries\color{dmgold}}{.}{0.55em}
  {\thmname{#1}\thmnumber{ #2}\thmnote{\normalfont\sffamily\color{dmslate}\ (#3)}}

\newtheoremstyle{dmremark}
  {2.6mm}{2.6mm}
  {\normalfont}{}
  {\sffamily\bfseries\color{dmmaroon}}{.}{0.55em}
  {\thmname{#1}\thmnumber{ #2}\thmnote{\normalfont\sffamily\color{dmslate}\ (#3)}}

\theoremstyle{dmtheorem}
\newtheorem{theorem}{Theorem}[section]
\newtheorem{proposition}[theorem]{Proposition}
\newtheorem{lemma}[theorem]{Lemma}
\newtheorem{corollary}[theorem]{Corollary}

\theoremstyle{dmdefinition}
\newtheorem{definition}[theorem]{Definition}
\newtheorem{assumption}[theorem]{Assumption}

\theoremstyle{dmconjecture}
\newtheorem{conjecture}[theorem]{Conjecture}

\theoremstyle{dmremark}
\newtheorem{remark}[theorem]{Remark}

\tcolorboxenvironment{theorem}{dmcaspine={dmbonewarm}{theorem}}
\tcolorboxenvironment{proposition}{dmcaspine={dmbonewarm}{theorem}}
\tcolorboxenvironment{lemma}{dmcaspine={dmbonewarm}{theorem}}
\tcolorboxenvironment{corollary}{dmcaspine={dmbonewarm}{theorem}}
\tcolorboxenvironment{definition}{dmcaspine={dmbonewarm}{definition}}
\tcolorboxenvironment{assumption}{dmcaspine={dmbonewarm}{assumption}}
\tcolorboxenvironment{conjecture}{dmcaspine={dmbonewarm}{conjecture}}

%% Proof environment with deep oxblood filled square QED mark.
\renewcommand\qedsymbol{\textcolor{dmoxblood}{\rule{1.4ex}{1.4ex}}}
\renewenvironment{proof}[1][\proofname]{%
  \par\pushQED{\qed}%
  \normalfont\topsep3pt\@plus2pt\relax
  \trivlist
  \item[\hskip\labelsep\sffamily\bfseries\color{dmslate}#1\@addpunct{.}]\ignorespaces
}{%
  \popQED\endtrivlist\@endpefalse
}

%% Lean 4 formal verification citation box sharing the unified Corner-Brackets margin.
\newenvironment{leanbox}[2][Lean 4 Verification]{%
  \begin{tcolorbox}[dmcaspine={dmbonewarm}{leanbox}]%
  \noindent
  {\sffamily\fontsize{8.5}{11}\selectfont\bfseries\color{dmink}#1}%
  \hfill
  {\ttfamily\fontsize{8.0}{10}\selectfont\color{dmoxblood}#2}\par
  \vspace{1.2mm}%
  {\color{dmrule}\hrule height 0.35pt}%
  \vspace{1.6mm}%
  \fontsize{9.2}{12.2}\selectfont\noindent\ignorespaces
}{%
  \end{tcolorbox}%
}

%% Compact, crisp bibliography styling matching the class typography.
\let\dm@origbib\thebibliography
\let\dm@origendbib\endthebibliography
\renewenvironment{thebibliography}[1]{%
  \dm@origbib{#1}%
  \fontsize{8.8}{11.2}\selectfont
  \setlength\itemsep{1.8pt}%
  \setlength\parsep{0pt}%
}{%
  \dm@origendbib
}

%% ------------------------------------------------------------------ hyperref (loaded last)
\RequirePackage[
  colorlinks=true,
  linkcolor=dmmaroon,
  citecolor=dmoxblood,
  urlcolor=dmoxblood,
  pdfborder={0 0 0},
]{hyperref}

\endinput
