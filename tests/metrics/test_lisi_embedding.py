import anndata as ad
import numpy as np
import pandas as pd
import pytest

import scib


@pytest.fixture
def embedded_cells():
    rng = np.random.default_rng(123)
    # Two equally represented batches and cell types. The custom embedding
    # separates types, whereas X_emb separates batches.
    n = 400
    labels = np.repeat(["type1", "type2"], n // 2)
    batches = np.tile(["batch1", "batch2"], n // 2)
    adata = ad.AnnData(
        X=np.zeros((n, 1), dtype=np.float32),
        obs=pd.DataFrame(
            {"label": pd.Categorical(labels), "batch": pd.Categorical(batches)},
            index=[f"cell{i}" for i in range(n)],
        ),
    )
    custom = rng.normal(scale=0.2, size=(n, 2))
    custom[:, 0] += (labels == "type2") * 10
    decoy = rng.normal(scale=0.2, size=(n, 2))
    decoy[:, 0] += (batches == "batch2") * 10
    adata.obsm["X_custom"] = custom
    adata.obsm["X_emb"] = decoy
    return adata


@pytest.mark.parametrize("with_default", [False, True])
def test_metrics_lisi_uses_requested_embedding(embedded_cells, with_default):
    adata = embedded_cells
    if not with_default:
        del adata.obsm["X_emb"]

    expected = [
        scib.me.clisi_graph(
            adata, label_key="label", type_="embed", use_rep="X_custom"
        ),
        scib.me.ilisi_graph(
            adata, batch_key="batch", type_="embed", use_rep="X_custom"
        ),
    ]
    assert np.isfinite(expected).all()
    # The alternative embedding must measurably differ, so comparing scores
    # is a test of representation selection, not just the return type.
    if with_default:
        decoy_scores = [
            scib.me.clisi_graph(
                adata, label_key="label", type_="embed", use_rep="X_emb"
            ),
            scib.me.ilisi_graph(
                adata, batch_key="batch", type_="embed", use_rep="X_emb"
            ),
        ]
        assert all(np.asarray(expected) > np.asarray(decoy_scores) + 0.25)
    result = scib.me.metrics(
        adata,
        adata,
        batch_key="batch",
        label_key="label",
        embed="X_custom",
        type_="embed",
        lisi_graph_=True,
        subsample=1.0,
    )
    np.testing.assert_allclose(result.loc[["cLISI", "iLISI"]].iloc[:, 0], expected)
