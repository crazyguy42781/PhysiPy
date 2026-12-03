from setuptools import setup, find_packages

classifiers = [
    "Development Status :: 4 - Beta",
    "Intended Audience :: Education",
    "License :: OSI Approved :: MIT License",
    "Programming Language :: Python :: 3",
]

setup(
    name='PhysiPy-Python',
    version='2.0.2',
    description='Python Library to Solve Physics Equations',
    long_description=open('README.md').read() + '\n\n' + open('CHANGELOG.txt').read(),
    url='',
    author='Rohan Kishore',
    author_email='rohankishore746@gmail.com',
    license='MIT',
    classifiers=classifiers,
    keywords=["physics", "calculator", "formulas"],
    packages=find_packages(),
)