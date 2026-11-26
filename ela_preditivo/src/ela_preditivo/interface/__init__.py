"""Interface web de tela única do artefato (direcionamento do orientador).

Camada de interação sobre o processamento já existente: recebe o CSV do paciente e os VCFs materno e paterno,
chama `pipeline.executar` sem reimplementar nada e devolve, na mesma tela, as estimativas, as curvas F(t) e as
bandas de credibilidade de 95 % efetivamente calculadas pelo modelo.

Depende do Flask, que é dependência **opcional** do pacote: `pip install -e "./ela_preditivo[interface]"`.
"""

from __future__ import annotations

__all__ = ["criar_app", "servir"]


def criar_app(*args, **kwargs):
    """Atalho para `ela_preditivo.interface.app.criar_app` (import tardio: o Flask é opcional)."""
    from .app import criar_app as _criar

    return _criar(*args, **kwargs)


def servir(*args, **kwargs):
    from .app import servir as _servir

    return _servir(*args, **kwargs)
