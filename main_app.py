import streamlit as st

# 1. Основна конфигурация на портала
st.set_page_config(
    page_title="Лабораторен Софтуерен Център",
    page_icon="🔬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Забрана за автоматичния превод на Chrome — той чупи страниците на Streamlit
# ("NotFoundError: Failed to execute 'removeChild' on 'Node'").
def _no_browser_translate():
    """Маркира страницата lang=bg / translate=no. Работи с новите (st.html с
    JavaScript) и със старите версии на Streamlit (components.html)."""
    js = """<script>
try {
  const d = window.parent.document;
  d.documentElement.setAttribute("lang", "bg");
  d.documentElement.setAttribute("translate", "no");
  d.documentElement.classList.add("notranslate");
  if (!d.querySelector('meta[name="google"]')) {
    const m = d.createElement("meta"); m.name = "google"; m.content = "notranslate";
    d.head.appendChild(m);
  }
} catch (e) {}
</script>"""
    import inspect
    try:
        if "unsafe_allow_javascript" in inspect.signature(st.html).parameters:
            st.html(js, unsafe_allow_javascript=True)
            return
    except Exception:
        pass
    try:
        import streamlit.components.v1 as _components
        _components.html(js, height=0)
    except Exception:
        pass


_no_browser_translate()

# Стилизирано заглавие
st.title("🧪 Централен лабораторен панел")
st.subheader("Изберете необходимия софтуерен модул:")
st.divider()

# 2. Разпределяне на програмите в 3 колони за по-добра видимост
col1, col2, col3 = st.columns(3)

with col1:
    st.markdown("### 📊 Аналитичен софтуер")
    if st.button("📈 Box-Behnken Design", use_container_width=True):
        st.switch_page("pages/Box- benhken.py")
    
   
    
    # НОВИЯТ МОДУЛ
    if st.button("🧮 MS Calculator", use_container_width=True):
        st.switch_page("pages/MS Calculator.py")

    if st.button("🔬 HRMS анализатор — Ficus carica", use_container_width=True):
        st.switch_page("pages/HRMS Ficus carica.py")

    if st.button("✂️ Фрагментно студио (MS/MS)", use_container_width=True):
        st.switch_page("pages/Fragment Studio.py")

with col2:
    st.markdown("### 🧪 Физикохимия")
    if st.button("💧 Surface Tension", use_container_width=True):
        st.switch_page("pages/Surface tension.py")
    
    if st.button("🌡️ Physico-chemical Params", use_container_width=True):
        st.switch_page("pages/Physico chemical parameters .py")
    
    if st.button("⚗️ TFC / TPC Analysis", use_container_width=True):
        st.switch_page("pages/TFC TPC.py")

with col3:
    st.markdown("### 📁 Протоколи")
    
    if st.button("📋 Protokol ALV", use_container_width=True):
        st.switch_page("pages/protokol alv.py")

st.divider()

# Долно каре с информация
st.info("💡 **Инструкция:** След като приключите работа с даден модул, можете да се върнете тук чрез менюто вляво.")
st.caption("Разработено за нуждите на лабораторията | 2024")
