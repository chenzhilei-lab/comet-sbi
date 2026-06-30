from setuptools import setup, find_packages

setup(
    name="comet-sbi",
    version="0.1.0",
    description="Small-sample Bias Inference Framework for Astronomy",
    author="Zhilei Chen",
    author_email="2604513@peizheng.edu.cn",
    packages=find_packages(),
    install_requires=[
        "numpy>=1.20",
        "scipy>=1.7",
        "matplotlib>=3.4",
    ],
    python_requires=">=3.8",
    url="https://github.com/chenzhilei-lab/comet-sbi",
    license="MIT",
)
