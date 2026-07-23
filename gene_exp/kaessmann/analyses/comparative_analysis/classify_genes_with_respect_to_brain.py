import pandas as pd
import math
from find_path import find_file
from sqlalchemy import create_engine

eng = create_engine('')
query = pd.read_sql_query('''select * from milena_db.NDD_genes_list_v3''', con=eng)
ndd = pd.DataFrame(query)
ndd = ndd['ensembl_id'].tolist()

def classify_genes_with_respect_to_brain(classification_version= 'v2', protein_coding=True, exclude_not_expressed=False, set_genes = ndd):
    
    if classification_version == 'v1':
        classif_df = pd.read_csv(find_file('classification_v1.tsv'), sep='\t', header=0)
    else:
        classif_df = pd.read_csv(find_file('gtex_classified.tsv'), sep='\t', header=0)
    
    if exclude_not_expressed:
        def remove_non_expressed(x):
            if not (x['exp_val'] < 4).all():
                return x
        g = classif_df.groupby('ensembl_id')
        classif_df = g.apply(remove_non_expressed)
        classif_df.reset_index(inplace=True, drop=True)
    
    if protein_coding:
        protein_genes = pd.read_csv(find_file('protein_coding_genes.txt'), sep='\t', header=0)
        protein_genes.rename(columns={'Gene stable ID':'ensembl_id'}, inplace=True)
        classif_df = classif_df[classif_df['ensembl_id'].isin(list(protein_genes['ensembl_id']))] #only taking protein coding genes!
    
    classif_df_ndd = classif_df[classif_df['ensembl_id'].isin(set_genes)]

    classif_df_ndd.reset_index(drop=True, inplace=True) 

    if classification_version == 'v1':
    
        def classify_genes(x):
            if (x['tissue_pref_exp_simple'] == 'uniform').all():
                x['NDD genes classification'] = 'uniformly_expressed'
            elif ~((x['tissue_pref_exp_simple'] == 'uniform').all()):
                x1 = x[x['tissue'].str.contains('Brain')]
                x2 = x[~(x['tissue'].str.contains('Brain'))]
                if (x1['tissue_pref_exp_simple'] == 'uniform').all() & (x2['tissue_pref_exp_simple'] != 'uniform').any():
                    x['NDD genes classification'] = 'widely_expressed'
                elif (x1['tissue_pref_exp_simple'] == 'downregulated').any(): # I should not have to make these changes but I think Siva has a mistake in his code!
                    x1 = x1[(x1['tissue_pref_exp_simple'] == 'downregulated')]
                    x1 = x1[(x1['exp_val'] == (x1['exp_val']).min())]
                    x['NDD genes classification'] = str(''.join(list(x1['tissue_pref_exp'])))
                elif (x1['tissue_pref_exp_simple'] == 'upregulated').any():
                    x1 = x1[(x1['tissue_pref_exp_simple'] == 'upregulated')]
                    x1 = x1[x1['exp_val'] == (x1['exp_val']).max()]
                    x['NDD genes classification'] = str(''.join(list(x1['tissue_pref_exp'].values)))
                else:
                    x['NDD genes classification'] = None
            return x
    
    elif classification_version == 'v2':
    
        def classify_genes(x):
            if (x['tissue_pref_exp_simple'] == 'uniform').all():
                x['NDD genes classification'] = 'uniformly_expressed'
            elif ~((x['tissue_pref_exp_simple'] == 'uniform').all()):
                x1 = x[x['tissue'].str.contains('Brain')]
                x2 = x[~(x['tissue'].str.contains('Brain'))]
                if ((x1['tip_val'].values > -2) & (x1['tip_val'].values < 2)).all() & (x1['exp_val'].values >= 4).any() & (x2['tissue_pref_exp_simple'] == 'upregulated').any():
                    x['NDD genes classification'] = 'upregulated_elsewhere'
                elif (x1['tissue_pref_exp_simple'] == 'downregulated').any():
                    x1 = x1[(x1['tissue_pref_exp_simple'] == 'downregulated')]
                    x1 = x1[(x1['exp_val'] == (x1['exp_val']).min())]
                    x['NDD genes classification'] = str(''.join(list(x1['tissue_pref_exp'])))
                elif (x1['tissue_pref_exp_simple'] == 'upregulated').any():
                    x1 = x1[(x1['tissue_pref_exp_simple'] == 'upregulated')]
                    x1 = x1[x1['exp_val'] == (x1['exp_val']).max()]
                    x['NDD genes classification'] = str(''.join(list(x1['tissue_pref_exp'].values)))
                else:
                    x['NDD genes classification'] = None
            return x

    g1 = classif_df_ndd.groupby('ensembl_id')
    
    classif_df_ndd = g1.apply(classify_genes)
    
    classif_df_ndd = classif_df_ndd[['ensembl_id','NDD genes classification']]

    classif_df_ndd.drop_duplicates(inplace=True)

    classif_df_ndd.reset_index(inplace=True, drop=True)

    classif_df_ndd.sort_values('ensembl_id', inplace=True)
    #I should have done all of this on one dataset and later separated haha

    return classif_df_ndd