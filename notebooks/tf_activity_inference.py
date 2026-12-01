import warnings
import numpy as np
import pandas as pd
from anndata import AnnData
grn_link = ppi_link = 'https://zenodo.org/records/11477837/files/grn_organism_06_04_24.csv'

def get_tf_activity(adata, organism: str, grn = 'collectri', 
                    verbose: bool = True, min_n: int = 5, use_raw: bool = False,
                    filter_pvals: bool = False, pval_thresh: float = 0.05,
                    hvg: bool = False, static: bool = True,
                    consensus: bool = True, 
                    **kwargs):
    """Wrapper of decoupler to estimate TF activity from single-cell transcriptomics data.

    Parameters
    ----------
    adata : AnnData
        Annotated single-cell data matrix 
    organism : str
        The organism of interest: either NCBI Taxonomy ID, common name, latin name or Ensembl name. 
        Organisms other than human will be translated from human data by orthology.
    grn : str, optional
        database to get the GRN, by default 'collectri'. Available options are ``collectri`` or ``dorothea``.
    min_n : int
        Minimum of targets per source. If less, sources are removed. By default 5.
    verbose : bool
        Whether to show progress.
    use_raw : bool
        Use AnnData its raw attribute.
    filter_pvals : bool
        whether to set TF activity estimates to 0 if it is insignificant according to pval_thresh
    pval_thresh : float
        significance threshold, by default 0.05. Used in conjunction with filter_pvals.
    hvg : bool
        whether to filter for HVGs (stored in `adata.var['highly_variable']`) prior to TF activity inference
    static : bool, optional
        whether to download a static version of the GRN DB or the most current, by default True
        for stable results and consistency with downstream analyses, recommended to use static = True
        only organism 'human', 'rat', and 'mouse' available for static
    consensus: bool, optional 
        whether to calculate the consensus score across methods, by default True
    kwargs : 
        passed to  `decoupler.decouple`.

    Returns
    -------
    estimate : DataFrame
        Consensus TF activity scores. Stored in `adata.obsm['consensus_estimate']`.
    pvals : DataFrame
        Obtained TF activity p-values. Stored in `adata.obsm['consensus_pvals']`.
    """
    import decoupler as dc
    #from decoupler.pre import extract


    if hvg:
        adata = adata[:, adata.var['highly_variable']].copy()
    else:
        adata = adata.copy()
    
    if not static:
        grn_map = {'collectri': dc.get_collectri, 'dorothea': dc.get_dorothea} # get_dorothea returns "A" confidence by default
        net = grn_map[grn](organism=organism, split_complexes=False) # builds on dorothea, used by Saez-Rodriguez lab
    else:
        net = pd.read_csv(grn_link.replace('grn', grn).replace('organism', organism), index_col = 0)
    # # reimplementation of dc.run_consensus, allowing all options in dc.decouple to be passed
    # dc.run_consensus(mat=adata, net=net, source='source', target='target', weight='weight', **kwargs)

    # m, r, c = extract(adata, use_raw=use_raw, verbose=verbose)
    if verbose:
        print('Running scores.')
    
    # # unnecessary, this is the default behavior    
    # if not kwargs:
    #     kwargs = {'methods': ['lm', 'ulm', 'wsum'], 
    #               'cns_metds': ['lm', 'ulm', 'wsum_norm']}
    # else:
    #     if 'methods' not in kwargs:
    #         kwargs['methods'] = ['lm', 'ulm', 'wsum']
    #     if 'cns_methods' not in kwargs and kwargs['methods'] == ['lm', 'ulm', 'wsum']:
    #         kwargs['cns_metds'] = ['lm', 'ulm', 'wsum_norm']

    dc.decouple(mat=adata, net=net, source='source', target='target', weight='weight', consensus = consensus,
                      min_n=min_n, verbose=verbose, use_raw=use_raw, **kwargs)

    if filter_pvals:
        estimate_key = [k for k in adata.obsm if k.endswith('_estimate')]
        pvals_key = [k for k in adata.obsm if k.endswith('_pvals')]
        
        if len(estimate_key) > 0 or len(pvals_key) > 0:
            warnings.warn('Multiple TF estimates/pvals, choosing first')
            
        adata.obsm[estimate_key[0]][adata.obsm[pvals_key[0]] > pval_thresh] = 0

    return adata




def tf_to_adata(adata: AnnData, estimate_key: str = 'consensus_estimate'):
    """Converts the TF activity results from `get_tf_activity` into its own AnnData object. 

    Parameters
    ----------
    adata : AnnData
        AnnData object with TF activity scores stored in `.obsm[estimate_key]`.
    estimate_key : str, optional
        `.obsm` key under which TF activity is stored, by default 'consensus_estimate'
    Returns
    -------
    tf_adata : AnnData
        AnnData object with input TF activity estimates stored in `.X`.
    """

    tf_adata = AnnData(X = adata.obsm[estimate_key], obs = adata.obs.copy())
    
    all_na = np.isnan(tf_adata.X).all(axis=0)
    n_dropped = len(np.where(all_na)[0])
    if n_dropped > 0:
        tf_adata = tf_adata[:,np.where(~all_na)[0]]
        warnings.warn('{} TFs with all NA scores were dropped'.format(n_dropped))
    
    return tf_adata        

