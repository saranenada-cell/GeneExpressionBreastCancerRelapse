import streamlit as st

st.set_page_config(
    page_title="GSE2034 Research Explorer",
    page_icon="🧬",
    layout="wide"
)

# Define dashboard pages
cohort_page = st.Page(
    "pages/1_Cohort_Overview.py",
    title="Introduction",
    icon="👥",
    default=True
)

expression_page = st.Page(
    "pages/2_Gene_Expression_Patterns.py",
    title="Gene Expression Patterns",
    icon="🧬"
)

prediction_page = st.Page(
    "pages/3_Predictive_Modeling.py",
    title="Predictive Modeling",
    icon="🤖"
)

survival_page = st.Page(
    "pages/4_Survival_Analysis.py",
    title="Survival Analysis",
    icon="📈"
)

next_page = st.Page(
    "pages/5_What_Next.py",
    title="What Next?",
    icon="🔬"
)

# Create navigation
navigation = st.navigation([
    cohort_page,
    expression_page,
    prediction_page,
    survival_page,
    next_page
])

navigation.run()
