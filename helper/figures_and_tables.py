import matplotlib.pyplot as plt
import numpy as np

def save_dataframe_as_table_jpg(
    df,
    output_path,
    title=None,
    col_width=0.25,
    font_size=10
):
    """
    Saves a pandas DataFrame as a JPG table with proper column spacing.
    """

    n_rows, n_cols = df.shape

    # Figure width kolon sayısına göre otomatik
    fig_width = max(10, n_cols * col_width * 21)
    fig_height = max(2, n_rows * 0.6)

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    ax.axis("off")

    table = ax.table(
        cellText=df.values,
        colLabels=df.columns,
        loc="center",
        cellLoc="center",
        colWidths=[col_width] * n_cols,
    )

    table.auto_set_font_size(False)
    table.set_fontsize(font_size)
    table.scale(1, 1.6)

    # Header'ı kalın yap
    for (row, col), cell in table.get_celld().items():
        if row == 0:
            cell.set_text_props(weight="bold")

    if title:
        plt.title(title, pad=20, fontsize=14)

    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()
