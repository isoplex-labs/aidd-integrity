% Isoplex Labs technical report class.
% Original article-based layout; not an official arXiv or conference style.
\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{isoplex-report}[2026/12/03 v1.6 Isoplex Labs technical reports]
\newif\ifisoplex@numericcitations
\DeclareOption{numericcitations}{\isoplex@numericcitationstrue}
\DeclareOption*{\PassOptionsToClass{\CurrentOption}{article}}
\ProcessOptions\relax
\LoadClass{article}

\RequirePackage{iftex}
% The supplied logo is PDF 1.7.
\ifXeTeX
  \AtBeginDocument{\special{pdf:minorversion 7}}
\fi
\ifPDFTeX
  \pdfminorversion=7\relax
  \RequirePackage[utf8]{inputenc}
\fi
\ifLuaTeX
  \pdfvariable minorversion=7\relax
\fi
\RequirePackage[T1]{fontenc}
\RequirePackage{mathpazo}
\RequirePackage[scaled=0.92]{helvet}
\RequirePackage{courier}
\RequirePackage{microtype}
\RequirePackage[left=27mm,right=27mm,top=24mm,bottom=25mm,
  headheight=16pt,headsep=8mm,footskip=11mm]{geometry}
\RequirePackage{graphicx}
\RequirePackage{xcolor}
\definecolor{BrandNavy}{HTML}{001541}
\definecolor{BrandBlue}{HTML}{0044AA}
\definecolor{TextGray}{HTML}{536174}
\definecolor{RuleGray}{HTML}{D6DCE5}
\definecolor{CodeBg}{HTML}{F5F7FA}
\RequirePackage{amsmath,amssymb}
\RequirePackage{booktabs,array}
\RequirePackage{enumitem}
\RequirePackage{caption}
\RequirePackage{fancyhdr}
\RequirePackage{titlesec}
\RequirePackage{listings}
\ifisoplex@numericcitations
  \RequirePackage[numbers,sort&compress]{natbib}
\else
  \RequirePackage{natbib}
  \bibpunct{[}{]}{,}{a}{,}{,}
\fi
\RequirePackage{hyperref}
\hypersetup{colorlinks=true,linkcolor=BrandBlue,citecolor=BrandBlue,
  urlcolor=BrandBlue,bookmarksnumbered=true,pdfcreator={LaTeX}}
\urlstyle{same}
\newcommand{\reportbibliography}[1]{\bibliographystyle{isoplex-report}\bibliography{#1}}

\newcommand{\@reportid}{TR-2026-001}
\newcommand{\@reportversion}{1.0}
\newcommand{\@reportcompany}{Isoplex Labs}
\newcommand{\@reportaffiliation}{Isoplex Labs}
\newcommand{\@reportshorttitle}{Technical Report}
\let\@reportsubtitle\@empty
\let\@reportkeywords\@empty
\let\@reportnotice\@empty
\newcommand{\@reportlogo}{assets/isoplex-logo.pdf}
\newcommand{\reportid}[1]{\gdef\@reportid{#1}}
\newcommand{\reportversion}[1]{\gdef\@reportversion{#1}}
\newcommand{\reportcompany}[1]{\gdef\@reportcompany{#1}}
\newcommand{\reportaffiliation}[1]{\gdef\@reportaffiliation{#1}}
\newcommand{\reportshorttitle}[1]{\gdef\@reportshorttitle{#1}}
\newcommand{\reportsubtitle}[1]{\gdef\@reportsubtitle{#1}}
\newcommand{\reportkeywords}[1]{\gdef\@reportkeywords{#1}}
\newcommand{\reportnotice}[1]{\gdef\@reportnotice{#1}}
\newcommand{\reportlogo}[1]{\gdef\@reportlogo{#1}}
\newcommand{\reportauthors}[1]{%
  \author{\begin{minipage}{0.97\textwidth}\centering #1\end{minipage}}}
\newcommand{\reportinstitutions}[1]{%
  \reportaffiliation{\begin{minipage}{\textwidth}\centering #1\end{minipage}}}

\setlength{\parindent}{1em}
\setlength{\parskip}{2pt}
\linespread{1.04}
\setlist{topsep=4pt,itemsep=2pt,parsep=0pt,leftmargin=1.5em}
\titleformat{\section}{\normalfont\large\bfseries}{\thesection}{0.7em}{}
\titleformat{\subsection}{\normalfont\normalsize\bfseries}{\thesubsection}{0.7em}{}
\titleformat{\subsubsection}{\normalfont\normalsize\itshape}{\thesubsubsection}{0.7em}{}
\titlespacing*{\section}{0pt}{15pt plus 3pt minus 2pt}{6pt}
\titlespacing*{\subsection}{0pt}{11pt plus 2pt minus 2pt}{4pt}
\titlespacing*{\subsubsection}{0pt}{9pt plus 2pt minus 2pt}{3pt}
\captionsetup{font=small,labelfont=bf,labelsep=period,
  justification=justified,singlelinecheck=false,skip=7pt}
\captionsetup[table]{position=top}
\newenvironment{reportcompacttable}{\fontsize{9}{11}\selectfont}{}
\setlength{\textfloatsep}{14pt plus 2pt minus 2pt}
\setlength{\floatsep}{10pt plus 2pt minus 2pt}
\setlength{\intextsep}{12pt plus 2pt minus 2pt}
\renewcommand{\topfraction}{0.90}
\renewcommand{\bottomfraction}{0.80}
\renewcommand{\textfraction}{0.10}
\renewcommand{\floatpagefraction}{0.75}
\setcounter{topnumber}{3}
\setcounter{bottomnumber}{2}
\setlength{\emergencystretch}{1.5em}
\clubpenalty=10000
\widowpenalty=10000
\displaywidowpenalty=10000
\raggedbottom

\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\sffamily\fontsize{8}{10}\selectfont\color{TextGray}\@reportcompany}
\fancyfoot[R]{\sffamily\fontsize{8}{10}\selectfont\color{TextGray}\thepage}
\renewcommand{\headrulewidth}{0.3pt}
\renewcommand{\headrule}{\begingroup\color{RuleGray}%
  \hrule height\headrulewidth width\headwidth\vskip-\headrulewidth\endgroup}
\renewcommand{\footrulewidth}{0pt}
\fancypagestyle{firstpage}{\fancyhead{}\renewcommand{\headrulewidth}{0pt}}

\renewcommand{\maketitle}{%
  \par\begingroup
  \thispagestyle{firstpage}
  \hypersetup{pdftitle={\@reportshorttitle},pdfauthor={\@reportcompany},
    pdfsubject={Technical report \@reportid}}
  \noindent
  \begin{minipage}[b]{0.55\textwidth}
    \IfFileExists{\@reportlogo}{%
      \vbox to 13.05mm{\vfil
        \hbox{\includegraphics[width=64mm,height=13.05mm,keepaspectratio]{\@reportlogo}}%
        \vfil}}%
      {\ClassWarning{isoplex-report}{Logo file not found: \@reportlogo}%
       {\sffamily\Large\bfseries\color{BrandNavy}\@reportcompany}}
  \end{minipage}
  \par\vspace{5mm}
  {\color{BrandBlue}\hrule height 0.6pt}
  \vspace{6mm}
  \begin{center}
    {\fontsize{24}{29}\selectfont\bfseries\@title\par}
    \ifx\@reportsubtitle\@empty\else
      \vspace{1.5mm}{\normalfont\fontsize{13}{16}\selectfont\@reportsubtitle\par}
    \fi
    \vspace{4mm}
    {\fontsize{10.5}{14}\selectfont\begin{tabular}[t]{c}\@author\end{tabular}\par}
    \vspace{1.5mm}
    {\fontsize{9}{11.3}\selectfont\color{black}\@reportaffiliation\par}
    \ifx\@reportnotice\@empty\else
      \vspace{2.5mm}{\sffamily\fontsize{8}{10}\selectfont\color{TextGray}\@reportnotice\par}
    \fi
  \end{center}
  \vspace{1mm}
  \endgroup
  \setcounter{footnote}{0}
}

\renewenvironment{abstract}{%
  \begin{list}{}{\setlength{\leftmargin}{8mm}\setlength{\rightmargin}{8mm}}
  \item[]\small
  {\centering\bfseries Abstract\par}\vspace{4pt}
  \noindent\ignorespaces
}{%
  \par
  \ifx\@reportkeywords\@empty\else
    \vspace{5pt}\noindent{\footnotesize\sffamily\textbf{Keywords: }\@reportkeywords\par}
  \fi
  \end{list}\vspace{2mm}
}

\lstdefinestyle{isoplex}{%
  basicstyle=\ttfamily\footnotesize,
  keywordstyle=\color{BrandBlue}\bfseries,
  commentstyle=\color{TextGray}\itshape,
  stringstyle=\color{BrandNavy},
  backgroundcolor=\color{CodeBg},
  frame=single,rulecolor=\color{RuleGray},framerule=0.3pt,
  xleftmargin=5pt,xrightmargin=5pt,framesep=5pt,
  breaklines=true,showstringspaces=false,columns=fullflexible,
  keepspaces=true,tabsize=2,aboveskip=10pt,belowskip=10pt
}
\lstset{style=isoplex}
\setlength{\bibsep}{3pt}
\renewcommand{\bibfont}{\small}
\AtBeginDocument{\renewcommand{\refname}{References}}
\endinput
