import streamlit as st
import pandas as pd
import numpy as np
import plotly.graph_objects as go

# ================== 页面设置 ==================
st.set_page_config(page_title="Transcriptome Expression Viewer")

st.title("🌡️ 高温胁迫下基因表达趋势（论文级）")

# ================== 文件上传 ==================
uploaded_file = st.file_uploader(
    "📂 上传 Excel（第一列 gene id，其余列为 时间点_重复，如 0h_1）",
    type=["xlsx"]
)

if uploaded_file:
    df = pd.read_excel(uploaded_file)
    df.columns = df.columns.astype(str)
    df.iloc[:, 0] = df.iloc[:, 0].astype(str)

    data = df.set_index(df.columns[0])

    # ================== 参数选项 ==================
    st.subheader("⚙️ 数据处理选项")
    use_log = st.checkbox("log2(TPM + 1)", value=True)
    use_zscore = st.checkbox("Z-score 标准化（按基因）", value=False)
    error_type = st.selectbox("误差线类型（需要重复）", ["无", "SD", "SE"])

    # ================== 基因输入 ==================
    genes_input = st.text_input(
        "🧬 输入基因 ID（多个用英文逗号分隔）",
        "CHR00069041"
    )

    if genes_input:
        genes = [g.strip() for g in genes_input.split(",")]

        fig = go.Figure()

        # ================== 作图 ==================
        for gene in genes:
            if gene not in data.index:
                st.warning(f"未找到基因：{gene}")
                continue

            row = data.loc[gene]

            # ---- 按时间点聚合（支持 0h_1 / 0h_2）----
            grouped = {}
            for col, val in row.items():
                tp = col.split("_")[0]
                grouped.setdefault(tp, []).append(val)

            times = list(grouped.keys())
            values = np.array([grouped[t] for t in times])

            # ---- log 转换 ----
            if use_log:
                values = np.log2(values + 1)

            means = values.mean(axis=1)

            # ---- Z-score ----
            if use_zscore and means.std() != 0:
                means = (means - means.mean()) / means.std()

            # ---- 误差线 ----
            error = None
            if values.shape[1] > 1:
                if error_type == "SD":
                    error = values.std(axis=1)
                elif error_type == "SE":
                    error = values.std(axis=1) / np.sqrt(values.shape[1])

            fig.add_trace(go.Scatter(
                x=times,
                y=means,
                mode="lines+markers",
                name=gene,
                line=dict(width=3, color="black"),
                marker=dict(size=7, color="black"),
                error_y=dict(
                    type="data",
                    array=error,
                    visible=error is not None,
                    thickness=1.5,
                    color="black"
                )
            ))

        # ================== 论文级样式（无坑版本） ==================
        fig.update_layout(
            title=dict(
                text="Gene Expression Trend Under Heat Stress",
                x=0.5,
                font=dict(size=18, color="black")
            ),

            plot_bgcolor="white",
            paper_bgcolor="white",

            xaxis=dict(
                title=dict(
                    text="Time",
                    font=dict(size=16, color="black")
                ),
                showline=True,
                linecolor="black",
                linewidth=2,
                ticks="outside",
                tickwidth=2,
                tickcolor="black",
                tickfont=dict(size=14, color="black"),
                showgrid=False
            ),

            yaxis=dict(
                title=dict(
                    text="Expression",
                    font=dict(size=16, color="black")
                ),
                showline=True,
                linecolor="black",
                linewidth=2,
                ticks="outside",
                tickwidth=2,
                tickcolor="black",
                tickfont=dict(size=14, color="black"),
                showgrid=False
            ),

            legend=dict(
                font=dict(size=13, color="black"),
                borderwidth=0
            )
        )

        st.plotly_chart(fig, use_container_width=True)

        # ================== 导出 ==================
        st.subheader("📤 导出图像（投稿用）")
        if st.button("导出 PNG（300 dpi）"):
            fig.write_image("expression_plot.png", scale=3)
            st.success("已导出 expression_plot.png（300 dpi）")
