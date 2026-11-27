"""Regles de comparaison entre deux recommandations (intervalles en annees)."""


def concordant(a, b) -> bool:
    """a et b sont des tuples (annees_min, annees_max).

    Deux recommandations concordent si l'un des intervalles est inclus dans l'autre
    (ex. 10 ans vs 7-10 ans). Meme regle que celle du depot CRCHUM. Deux intervalles qui
    se chevauchent sans inclusion (ex. 3-5 ans vs 5-10 ans) sont discordants.
    """
    return (b[0] <= a[0] and a[1] <= b[1]) or (a[0] <= b[0] and b[1] <= a[1])


def gap(a, b) -> float:
    """Ecart minimal incompressible (annees) entre deux intervalles ; 0 s'ils se chevauchent.

    Un ecart de 0 n'implique pas la concordance (voir `concordant`).
    """
    return max(0.0, a[0] - b[1], b[0] - a[1])
