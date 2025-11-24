#include "mainwindow.h"
#include "ui_mainwindow.h"
#include <QLineSeries>
#include <QChart>
#include <QChartView>
#include <QValueAxis>
#include <QVBoxLayout>
#include <QMessageBox>
#include <fstream>
#include <cmath>
#include <algorithm>

using namespace std;

// Vector operations
template <typename T>
T innerProd(const vector<T>& lhs, const vector<T>& rhs) {
    T result = 0;
    auto rhs_it = rhs.cbegin();
    for (auto& i : lhs) {
        result += i * *(rhs_it++);
    }
    return result;
}

template <typename T>
vector<T> operator*(const vector<T>& lhs, const T& rhs) {
    vector<T> result;
    result.resize(lhs.size());
    copy(lhs.cbegin(), lhs.cend(), result.begin());
    for (auto& t : result)
        t *= rhs;
    return result;
}

template <typename T>
vector<T> operator+(const vector<T>& lhs, const vector<T>& rhs) {
    vector<T> result;
    if (lhs.size() != rhs.size())
        return result;
    result.resize(lhs.size());
    auto lhs_it = lhs.cbegin();
    auto rhs_it = rhs.cbegin();
    for_each(result.begin(), result.end(), [&lhs_it, &rhs_it](T& t) {
        t = (*(lhs_it++)) + (*(rhs_it++));
    });
    return result;
}

template <typename T>
vector<T> operator-(const vector<T>& v) {
    vector<T> result;
    result.resize(v.size());
    auto v_it = v.cbegin();
    for_each(result.begin(), result.end(), [&v_it](T& t) {
        t = -(*(v_it++));
    });
    return result;
}

MainWindow::MainWindow(QWidget *parent)
    : QMainWindow(parent)
    , ui(new Ui::MainWindow)
{
    ui->setupUi(this);

    connect(ui->calculateButton, &QPushButton::clicked, this, &MainWindow::onCalculateClicked);
}

MainWindow::~MainWindow()
{
    delete ui;
}

// Variant 10, first function
double MainWindow::F1(const vector<double>& x) {
    return (x[0] - 5) * (x[0] - 5) * (x[1] - 1) * (x[1] - 1) +
           70 * (x[0] - 5) * (x[0] - 5) + (x[1] - 4) * (x[1] - 4);
}

// Variant 10, second function
double MainWindow::F2(const vector<double>& x) {
    double denominator = (x[0] - 5) * (x[0] - 5) * (x[1] - 7) * (x[1] - 7) +
                        10 * (x[0] - 5) * (x[0] - 5) + (x[1] - 4) * (x[1] - 4) + 1;

    // Protection against division by zero or very small numbers
    if (fabs(denominator) < 1e-100) {
        return -1e100;
    }

    return -1.0 / denominator;
}

// Numerical gradient
vector<double> MainWindow::GradF(double (*F)(const vector<double>&), const vector<double>& x) {
    vector<double> dv(x.size()), res(x.size());
    const double dx = 1e-9;
    for (int i = 0; i < int(x.size()); i++) {
        dv[i] = dx;
        double f_plus = F(x + dv);
        double f_curr = F(x);

        // Check for NaN or Inf
        if (!isfinite(f_plus) || !isfinite(f_curr)) {
            res[i] = 0;
        } else {
            res[i] = (f_plus - f_curr) / dx;
        }
        dv[i] = 0;
    }
    return res;
}

// One-dimensional optimization
double MainWindow::FindMin(double (*F)(const vector<double>&), const vector<double>& s, const vector<double>& p) {
    const double eps = ui->oneDimEpsEdit->text().toDouble();
    double a = 0, b = 1e5, d;
    int max_iterations = 1000;
    int iter = 0;

    do {
        d = b - a;
        double f1 = F(s + (p * (d / 4)));
        double f2 = F(s + (p * (d / 2)));
        double f3 = F(s + (p * (3 * d / 4)));

        // Check for invalid values
        if (!isfinite(f1) || !isfinite(f2) || !isfinite(f3)) {
            break;
        }

        if (f1 < f2) {
            b = a + d / 2;
        }
        else if (f3 < f2) {
            a = a + d / 2;
        }
        else {
            a = a + d / 4;
            b = b - d / 4;
        }

        iter++;
        if (iter > max_iterations) break;

    } while (fabs(a - b) >= eps);

    return (a + b) / 2;
}

// Fletcher-Rieves Method
vector<double> MainWindow::FletcherRievesMethod(int spaceSize, double (*F)(const vector<double>&)) {
    const double EPS = ui->algorithmEpsEdit->text().toDouble();

    vector<double> x;
    x.resize(spaceSize);
    x[0] = ui->x0Edit->text().toDouble();
    x[1] = ui->x1Edit->text().toDouble();

    iterations.clear();
    iterations.push_back(x);

    vector<double> p = -GradF(F, x);
    double gradSquare = innerProd(p, p);

    int numIter = 0;

    do {
        numIter++;
        double alpha, beta, newGradSquare;
        vector<double> newGrad;

        alpha = FindMin(F, x, p);
        x = x + p * alpha;
        iterations.push_back(x);

        newGrad = -GradF(F, x);
        newGradSquare = innerProd(newGrad, newGrad);

        if (numIter % (2 * spaceSize) == 0)
            beta = 0;
        else
            beta = newGradSquare / gradSquare;

        p = newGrad + p * beta;
        gradSquare = newGradSquare;

    } while (gradSquare > EPS);

    ui->iterationsLabel->setText(QString("Количество итераций: %1").arg(numIter));
    ui->solutionLabel->setText(QString("Решение: x0 = %1, x1 = %2").arg(x[0], 0, 'f', 6).arg(x[1], 0, 'f', 6));
    ui->valueLabel->setText(QString("Значение функции: %1").arg(F(x), 0, 'f', 10));

    return x;
}

void MainWindow::onCalculateClicked() {
    iterations.clear();

    // Choose which function to minimize
    double (*selectedFunc)(const vector<double>&) = nullptr;
    if (ui->function1Radio->isChecked()) {
        selectedFunc = [](const vector<double>& x) -> double {
            return (x[0] - 5) * (x[0] - 5) * (x[1] - 1) * (x[1] - 1) +
                   70 * (x[0] - 5) * (x[0] - 5) + (x[1] - 4) * (x[1] - 4);
        };
    } else {
        selectedFunc = [](const vector<double>& x) -> double {
            double denominator = (x[0] - 5) * (x[0] - 5) * (x[1] - 7) * (x[1] - 7) +
                                10 * (x[0] - 5) * (x[0] - 5) + (x[1] - 4) * (x[1] - 4) + 1;
            if (fabs(denominator) < 1e-100) {
                return -1e100;
            }
            return -1.0 / denominator;
        };
    }

    FletcherRievesMethod(2, selectedFunc);

    drawChart();

    // Save to file
    QString filename = ui->filenameEdit->text();
    if (!filename.isEmpty()) {
        ofstream fs(filename.toStdString());
        for (const auto& point : iterations) {
            fs << point[0] << ";" << point[1] << ";" << selectedFunc(point) << endl;
        }
        fs.close();
    }
}

void MainWindow::drawChart() {
    QChart* chart = new QChart();
    chart->setTitle("Траектория метода сопряженных градиентов");

    // Get selected function
    double (*selectedFunc)(const vector<double>&) = nullptr;
    if (ui->function1Radio->isChecked()) {
        selectedFunc = [](const vector<double>& x) -> double {
            return (x[0] - 5) * (x[0] - 5) * (x[1] - 1) * (x[1] - 1) +
                   70 * (x[0] - 5) * (x[0] - 5) + (x[1] - 4) * (x[1] - 4);
        };
    } else {
        selectedFunc = [](const vector<double>& x) -> double {
            double denominator = (x[0] - 5) * (x[0] - 5) * (x[1] - 7) * (x[1] - 7) +
                                10 * (x[0] - 5) * (x[0] - 5) + (x[1] - 4) * (x[1] - 4) + 1;
            if (fabs(denominator) < 1e-100) {
                return -1e100;
            }
            return -1.0 / denominator;
        };
    }

    // Find bounds for the chart
    double minX = iterations[0][0], maxX = iterations[0][0];
    double minY = iterations[0][1], maxY = iterations[0][1];

    for (const auto& point : iterations) {
        minX = min(minX, point[0]);
        maxX = max(maxX, point[0]);
        minY = min(minY, point[1]);
        maxY = max(maxY, point[1]);
    }

    // Expand bounds
    double rangeX = maxX - minX;
    double rangeY = maxY - minY;
    if (rangeX < 1e-6) rangeX = 10;
    if (rangeY < 1e-6) rangeY = 10;

    minX -= rangeX * 0.3;
    maxX += rangeX * 0.3;
    minY -= rangeY * 0.3;
    maxY += rangeY * 0.3;

    // Draw isolines for selected iterations
    vector<int> isoline_indices;
    if (iterations.size() > 10) {
        isoline_indices = {0,
                          static_cast<int>(iterations.size()/4),
                          static_cast<int>(iterations.size()/2),
                          static_cast<int>(3*iterations.size()/4),
                          static_cast<int>(iterations.size()-1)};
    } else {
        for (size_t i = 0; i < iterations.size(); i += max(size_t(1), iterations.size()/5)) {
            isoline_indices.push_back(static_cast<int>(i));
        }
    }

    // Draw isolines
    for (int idx : isoline_indices) {
        if (idx >= int(iterations.size())) continue;

        double targetValue = selectedFunc(iterations[idx]);
        QLineSeries* isolineSeries = new QLineSeries();
        isolineSeries->setName(QString("Изолиния %1").arg(targetValue, 0, 'f', 2));

        QPen pen;
        pen.setStyle(Qt::DashLine);
        pen.setColor(QColor(200, 200, 200, 150));
        pen.setWidth(1);

        // Simple isoline drawing using parametric approach
        int numPoints = 200;
        for (int i = 0; i <= numPoints; i++) {
            double angle = 2.0 * M_PI * i / numPoints;

            // Search for radius at this angle where f(x) = targetValue
            double r_min = 0.0;
            double r_max = max(rangeX, rangeY) * 2;

            for (int iter = 0; iter < 30; iter++) {
                double r = (r_min + r_max) / 2;
                vector<double> testPoint = {
                    iterations[idx][0] + r * cos(angle),
                    iterations[idx][1] + r * sin(angle)
                };

                double val = selectedFunc(testPoint);

                if (fabs(val - targetValue) < fabs(targetValue) * 0.01) {
                    if (testPoint[0] >= minX && testPoint[0] <= maxX &&
                        testPoint[1] >= minY && testPoint[1] <= maxY) {
                        isolineSeries->append(testPoint[0], testPoint[1]);
                    }
                    break;
                }

                if (val > targetValue) {
                    r_max = r;
                } else {
                    r_min = r;
                }
            }
        }

        if (isolineSeries->count() > 0) {
            chart->addSeries(isolineSeries);
        } else {
            delete isolineSeries;
        }
    }

    // Trajectory line
    QLineSeries* trajectorySeries = new QLineSeries();
    trajectorySeries->setName("Траектория");

    QPen trajectoryPen;
    trajectoryPen.setColor(Qt::red);
    trajectoryPen.setWidth(3);
    trajectorySeries->setPen(trajectoryPen);

    for (const auto& point : iterations) {
        trajectorySeries->append(point[0], point[1]);
    }

    chart->addSeries(trajectorySeries);

    // Set up axes
    QValueAxis* axisX = new QValueAxis();
    axisX->setTitleText("x₀");
    axisX->setLabelFormat("%.2f");
    axisX->setRange(minX, maxX);
    chart->addAxis(axisX, Qt::AlignBottom);

    QValueAxis* axisY = new QValueAxis();
    axisY->setTitleText("x₁");
    axisY->setLabelFormat("%.2f");
    axisY->setRange(minY, maxY);
    chart->addAxis(axisY, Qt::AlignLeft);

    for (auto series : chart->series()) {
        series->attachAxis(axisX);
        series->attachAxis(axisY);
    }

    QChartView* chartView = new QChartView(chart);
    chartView->setRenderHint(QPainter::Antialiasing);

    // Replace old chart
    QWidget* oldWidget = ui->chartWidget;
    if (oldWidget && oldWidget->layout()) {
        QLayoutItem* item;
        while ((item = oldWidget->layout()->takeAt(0)) != nullptr) {
            delete item->widget();
            delete item;
        }
        delete oldWidget->layout();
    }

    QVBoxLayout* layout = new QVBoxLayout(ui->chartWidget);
    layout->addWidget(chartView);
    ui->chartWidget->setLayout(layout);
}

void MainWindow::drawIsolines() {
    // Moved to drawChart for better integration
}

