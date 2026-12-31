"""进入 src 目录后运行 python -m manim vector_calculus.py GradientLesson"""
from stage import Lecture
from gradient import gradient

class GradientLesson(Lecture):
    length=72
    diagram=staticmethod(gradient)

from divergence import divergence
class DivergenceLesson(Lecture):
    length=81
    diagram=staticmethod(divergence)

from curl import curl
class CurlLesson(Lecture):
    length=93
    diagram=staticmethod(curl)

from review import review
class ComparisonLesson(Lecture):
    length=33
    diagram=staticmethod(review)
