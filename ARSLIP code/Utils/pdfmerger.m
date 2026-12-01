filenum='25_7'
output=['D:\PaulB\PaulB\fitting_graphs\fitgraph\' filenum '\' filenum '_multigraph_v9-3.pdf'];
pdf1=['D:\PaulB\PaulB\fitting_graphs\fitgraph\' filenum filesep filenum '_multigraph_v9-2.pdf'];
pdf2=['D:\PaulB\PaulB\fitting_graphs\fitgraph\' filenum filesep filenum '_fit_params_v2.pdf'];
pdf3=['D:\PaulB\PaulB\fitting_graphs\fitgraph\' filenum '\' filenum '_rsquaredfits_v2.pdf'];
% append_pdfs(output, pdf1,pdf2)
mergePdfs({pdf1,pdf2,pdf3},output)